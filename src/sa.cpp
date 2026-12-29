#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include <Eigen/SparseCholesky>

#include "sa_precond.h"
#include "sa_sampler.h"
#include "sa_stopper.h"
#include "workers.h"

namespace {

// parallel and feasibility constants
constexpr int PARALLEL_PAIR_THRESHOLD = 8;
constexpr int MAX_BACKTRACK_HALVINGS = 20;
constexpr double MAX_IMPLIED_CORR = 1.0 - 1e-9;
constexpr double MIN_POSITIVE_SCALE = 1e-6;
constexpr double MAX_POSITIVE_SCALE = 1e6;

// base Fisher and batch-means stopping constants
constexpr int BASE_FISHER_TARGET_HITS = 16;
constexpr int CURVATURE_BATCH_MULT = 8;
constexpr int BM_INIT_MULT = 4;
constexpr double BM_SCALE_C = 0.25;
constexpr int BM_MIN_BATCHES = 4;
constexpr int MAX_AUTO_ITERS = 100000000;

using Clock = std::chrono::steady_clock;

// Phases recorded on the SA path.
enum class SaPhase { start = 0, warmup = 1, sqn = 2, averaging = 3 };

// Human-readable name for a recorded SA phase.
// @param PHASE Current SA phase.
const char *phase_label(const SaPhase PHASE) {
  switch (PHASE) {
    case SaPhase::start: return "Start";
    case SaPhase::warmup: return "Phase 1 (Burn-in, warm-up)";
    case SaPhase::sqn: return "Phase 2 (Burn-in, SQN)";
    case SaPhase::averaging: return "Phase 3 (Averaging)";
  }
  return "SA";
}

// Run a pair worker in parallel above PARALLEL_PAIR_THRESHOLD.
// @param worker RcppParallel worker.
// @param NPAIRS Number of pairs to process.
template <class Worker>
void reduce_pairs(Worker &worker, const std::size_t NPAIRS) {
  if (static_cast<int>(NPAIRS) >= PARALLEL_PAIR_THRESHOLD) {
    RcppParallel::parallelReduce(0, NPAIRS, worker, 4);
  } else {
    worker(0, NPAIRS);
  }
}

// Read a required named entry from an Rcpp list.
// @param CFG Configuration list.
// @param NAME Element name.
template <typename T>
T cfg_require(const Rcpp::List &CFG, const char *NAME) {
  if (!CFG.containsElementNamed(NAME)) {
    Rcpp::stop("Missing required SA configuration entry '%s'.", NAME);
  }
  SEXP val = CFG[NAME];
  if (Rf_isNull(val)) {
    Rcpp::stop("Missing required SA configuration entry '%s'.", NAME);
  }
  return Rcpp::as<T>(val);
}

// Read an optional integer entry from an Rcpp list, or -1 when missing or NULL.
// @param CFG Configuration list.
// @param NAME Element name.
int cfg_optional_int(const Rcpp::List &CFG, const char *NAME) {
  if (!CFG.containsElementNamed(NAME)) return -1;
  SEXP val = CFG[NAME];
  if (Rf_isNull(val)) return -1;
  return Rcpp::as<int>(val);
}

// Ceiling of a positive value capped at MAX_AUTO_ITERS.
// @param VALUE Input scalar.
int safe_ceil_int(const double VALUE) {
  if (!std::isfinite(VALUE) || VALUE <= 0.0) return 1;
  return static_cast<int>(std::ceil(std::min(VALUE, static_cast<double>(MAX_AUTO_ITERS))));
}

// Build user-space Fisher blocks for one group.
// @param S Group structure.
workers::BlockPartition build_group_partition(const model::Structure &S) {
  workers::BlockPartition part;
  part.block_id.assign(S.d, -1);
  part.local_pos.assign(S.d, -1);

  // append one deduplicated block of unassigned indices
  auto add_block = [&](const std::vector<int> &MEMBERS) {
    if (MEMBERS.empty()) return;
    const int bid = static_cast<int>(part.members.size());
    std::vector<int> clean;
    clean.reserve(MEMBERS.size());
    for (const int idx : MEMBERS) {
      if (idx >= 0 && idx < S.d && part.block_id[idx] < 0) {
        part.block_id[idx] = bid;
        part.local_pos[idx] = static_cast<int>(clean.size());
        clean.push_back(idx);
      }
    }
    if (!clean.empty()) part.members.push_back(std::move(clean));
  };

  // one block per item
  for (int k = 0; k < S.p; k++) {
    std::vector<int> item_pars;
    const int tk = S.items.tau_offset(k);
    for (int c = 0; c < S.items.cat(k) - 1; c++) item_pars.push_back(tk + c);
    for (const int idx : S.lambda_index[k]) item_pars.push_back(idx);
    if (S.nu_index[k] >= 0) item_pars.push_back(S.nu_index[k]);
    if (S.scale_index[k] >= 0) item_pars.push_back(S.scale_index[k]);
    for (const int idx : S.kappa_index[k]) item_pars.push_back(idx);
    add_block(item_pars);
  }

  // one latent block when within the dense block cap
  std::vector<int> latent_pars;
  for (int i = 0; i < S.ncorr; i++) latent_pars.push_back(S.first.corr + i);
  for (int i = 0; i < S.nvar; i++) latent_pars.push_back(S.first.logsd + i);
  for (int i = 0; i < S.nreg; i++) latent_pars.push_back(S.first.beta + i);
  for (int i = 0; i < S.nmean; i++) latent_pars.push_back(S.first.alpha + i);
  for (int i = 0; i < S.ngam; i++) latent_pars.push_back(S.first.gamma + i);
  if (static_cast<int>(latent_pars.size()) <= sa::MAX_PROJECTED_BLOCK_SIZE) {
    add_block(latent_pars);
  }

  // remaining parameters as singletons
  for (int i = 0; i < S.d; i++) {
    if (part.block_id[i] < 0) add_block({i});
  }
  return part;
}

// Model state, constraints, feasibility checks and stochastic oracles.
struct SaEngine {
  // model, data and linear constraint map
  const model::Groups groups;
  std::vector<pairs::GroupData> data;
  const bool constrained;
  const bool can_use_blocks;
  const Eigen::SparseMatrix<double> K_sparse;
  const Eigen::VectorXd C_offset;
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> KtK_solver;
  bool KtK_valid = false;

  // run dimensions and options
  const int df;
  const int batch_size;
  const int epoch_length;
  const double n_obs;
  const bool verbose;

  // pair partitions and uniform sampler
  std::vector<std::vector<int>> rescov_pairs;
  std::vector<workers::BlockPartition> group_partitions;
  sa::PairSampler sampler;
  const int min_support;

  // current free-space iterate and decoded group matrices
  Eigen::VectorXd x;
  std::vector<model::Matrices> current;

  // iteration and step counters
  int iter = 0;
  int rejections = 0;
  int skipped = 0;
  int halved_steps = 0;
  double fisher_pairs = 0.0;

  // recorded path
  std::vector<Eigen::VectorXd> path_vector;
  std::vector<int> path_iter;
  std::vector<int> path_phase;

  // Build the SA engine state from validated R inputs.
  // @param GROUPS Validated group structures.
  // @param START Starting free-space parameter vector.
  // @param K Linear constraint matrix.
  // @param C Linear constraint offset.
  // @param DATA Group data list.
  // @param PAIRS_PER_ITERATION Pairs sampled per gradient step.
  // @param SEED RNG seed.
  // @param VERBOSE Print progress lines when true.
  SaEngine(model::Groups GROUPS, const Eigen::Ref<const Eigen::VectorXd> START,
           const Eigen::Ref<const Eigen::MatrixXd> K, const Eigen::Ref<const Eigen::VectorXd> C,
           const Rcpp::List &DATA, const int PAIRS_PER_ITERATION, const int SEED, const bool VERBOSE)
    : groups(std::move(GROUPS)),
      constrained(K.size() > 0),
      can_use_blocks(std::all_of(groups.structure.begin(), groups.structure.end(),
                                 [](const model::Structure &s) { return s.nimplied == 0; })),
      K_sparse(K.sparseView()),
      C_offset(C),
      df(START.size()),
      batch_size(std::min(std::max(1, PAIRS_PER_ITERATION), groups.npairs)),
      epoch_length((groups.npairs + batch_size - 1) / batch_size),
      n_obs(groups.n),
      verbose(VERBOSE),
      rescov_pairs(groups.ngroups),
      sampler(groups, SEED),
      min_support(sa::compute_min_support(groups, constrained ? &K_sparse : nullptr)),
      x(START) {
    if (constrained) {
      const Eigen::SparseMatrix<double> KtK = (K_sparse.transpose() * K_sparse).pruned();
      KtK_solver.compute(KtK);
      KtK_valid = (KtK_solver.info() == Eigen::Success);
    }
    data.reserve(groups.ngroups);
    group_partitions.reserve(can_use_blocks ? groups.ngroups : 0);
    for (int g = 0; g < groups.ngroups; g++) {
      data.emplace_back(Rcpp::as<Rcpp::List>(DATA[g]));
      const model::Structure &S = groups.structure[g];
      if (can_use_blocks) group_partitions.push_back(build_group_partition(S));
      for (int r = 0; r < S.items.npairs && S.has_rescov; r++) {
        const int k = S.items.pair_k[r], l = S.items.pair_l[r];
        if (S.rescov_index(k, l) >= 0 || S.theta(k, l) != 0.0) rescov_pairs[g].push_back(r);
      }
    }
  }

  // Elapsed wall-clock seconds since START_TIME.
  // @param START_TIME Reference timestamp.
  static double elapsed_seconds(const Clock::time_point START_TIME) {
    return std::chrono::duration<double>(Clock::now() - START_TIME).count();
  }

  // Map a free-space parameter vector to user space.
  // @param FREE_VEC Free-space parameter vector.
  Eigen::VectorXd expand(const Eigen::VectorXd &FREE_VEC) const {
    return constrained ? Eigen::VectorXd(K_sparse * FREE_VEC + C_offset) : FREE_VEC;
  }

  // Map a free-space direction vector to user space.
  // @param FREE_DIR Free-space direction vector.
  Eigen::VectorXd expand_direction(const Eigen::VectorXd &FREE_DIR) const {
    return constrained ? Eigen::VectorXd(K_sparse * FREE_DIR) : FREE_DIR;
  }

  // Project a user-space gradient vector into free space.
  // @param USER_VEC User-space vector.
  Eigen::VectorXd project_user(const Eigen::VectorXd &USER_VEC) const {
    return constrained ? Eigen::VectorXd(K_sparse.transpose() * USER_VEC) : USER_VEC;
  }

  // Pull back a user-space tangent u to free space, false if misaligned.
  // @param USER_DIR User-space tangent vector.
  // @param FREE_DIR Output free-space tangent vector.
  bool project_tangent(const Eigen::VectorXd &USER_DIR, Eigen::VectorXd &FREE_DIR) const {
    if (!constrained) {
      FREE_DIR = USER_DIR;
      return true;
    }
    if (!KtK_valid) return false;
    const double u_norm2 = USER_DIR.squaredNorm();
    if (u_norm2 <= 1e-24) return false;
    FREE_DIR = KtK_solver.solve(K_sparse.transpose() * USER_DIR);
    if (!FREE_DIR.allFinite()) return false;
    const double resid2 = (K_sparse * FREE_DIR - USER_DIR).squaredNorm();
    return resid2 <= 1e-12 * u_norm2;
  }

  // Project a user-space diagonal curvature vector through K.
  // @param USER_DIAG User-space diagonal vector.
  Eigen::VectorXd project_diagonal(const Eigen::VectorXd &USER_DIAG) const {
    if (!constrained) return USER_DIAG;
    Eigen::VectorXd free_diag = Eigen::VectorXd::Zero(df);
    for (int col = 0; col < df; col++) {
      double acc = 0.0;
      for (Eigen::SparseMatrix<double>::InnerIterator it(K_sparse, col); it; ++it) {
        acc += it.value() * it.value() * USER_DIAG(it.row());
      }
      free_diag(col) = acc;
    }
    return free_diag;
  }

  // Backtrack CANDIDATE toward FALLBACK until feasible.
  // @param CANDIDATE Proposed free-space vector.
  // @param FALLBACK Known feasible free-space vector.
  Eigen::VectorXd ensure_feasible(const Eigen::VectorXd &CANDIDATE, const Eigen::VectorXd &FALLBACK) const {
    if (!CANDIDATE.allFinite()) return FALLBACK;
    if (is_feasible(groups.matrices(expand(CANDIDATE)))) return CANDIDATE;
    double weight = 0.5;
    for (int attempt = 1; attempt < MAX_BACKTRACK_HALVINGS; attempt++) {
      const Eigen::VectorXd blended = weight * CANDIDATE + (1.0 - weight) * FALLBACK;
      if (blended.allFinite() && is_feasible(groups.matrices(expand(blended)))) return blended;
      weight *= 0.5;
    }
    return FALLBACK;
  }

  // Check domain constraints on decoded group matrices.
  // @param PARS Group parameter matrices.
  bool is_feasible(const std::vector<model::Matrices> &PARS) const {
    constexpr double MAX_CORR_SQ = MAX_IMPLIED_CORR * MAX_IMPLIED_CORR;
    constexpr double MIN_RESID_VAR = MIN_POSITIVE_SCALE * MIN_POSITIVE_SCALE;
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Matrices &par = PARS[g];
      const model::Structure &S = groups.structure[g];
      // finite loadings, scales and strictly ordered thresholds
      if (!par.lambda_ib_inv.allFinite() || !par.sd.allFinite() ||
          !(par.sd.array() > MIN_POSITIVE_SCALE).all() || !(par.sd.array() < MAX_POSITIVE_SCALE).all()) return false;
      if (S.nimplied > 0 && !par.implied_jacobian.allFinite()) return false;
      if (!S.standardised) {
        if (!par.scale.allFinite() || !(par.scale.array() > MIN_POSITIVE_SCALE).all() ||
            !(par.scale.array() < MAX_POSITIVE_SCALE).all() || !par.tau_std.allFinite() ||
            !par.location.allFinite() || (S.nx > 0 && !par.pi_std.allFinite())) return false;
        for (int k = 0; k < S.p; k++) {
          if (S.rsd[k] && S.scale_index[k] >= 0 &&
              (!std::isfinite(par.residual_var(k)) || par.residual_var(k) <= MIN_RESID_VAR)) {
            return false;
          }
        }
      }
      for (int k = 0; k < S.p; k++) {
        const int tk = S.items.tau_offset(k);
        for (int c = 1; c < S.items.cat(k) - 1; c++) {
          if (!(par.tau(tk + c) > par.tau(tk + c - 1))) return false;
        }
      }
      // positive definite psi and implied pairwise correlations in (-1, 1)
      if (S.latcov == model::LatCov::direct && (!par.psi.allFinite() || par.psi.llt().info() != Eigen::Success))
        return false;
      if (S.latcov == model::LatCov::lkj && S.ncorr > 0 &&
          (!par.lkj_w.allFinite() || !(par.lkj_w.array() > MIN_POSITIVE_SCALE).all()))
        return false;
      const Eigen::VectorXd sc = S.standardised ? Eigen::VectorXd::Ones(S.p) : par.scale;
      const Eigen::VectorXd v = par.common_var.cwiseProduct(sc.cwiseAbs2());
      if (!v.allFinite()) return false;
      // check implied correlation of one pair
      auto pair_corr_ok = [&](const int r) {
        const double rho = pairs::Pair(par, r, false).rho;
        return std::isfinite(rho) && std::abs(rho) < MAX_IMPLIED_CORR;
      };
      for (const int r : rescov_pairs[g]) {
        if (!pair_corr_ok(r)) return false;
      }
      if (v.maxCoeff() < MAX_IMPLIED_CORR) continue;
      for (int r = 0; r < S.items.npairs; r++) {
        if (v(S.items.pair_k[r]) * v(S.items.pair_l[r]) >= MAX_CORR_SQ && !pair_corr_ok(r)) return false;
      }
    }
    return true;
  }

  // Decode and commit CANDIDATE if feasible.
  // @param CANDIDATE Proposed free-space vector.
  bool move_to(const Eigen::VectorXd &CANDIDATE) {
    if (!CANDIDATE.allFinite()) return false;
    std::vector<model::Matrices> pars = groups.matrices(expand(CANDIDATE));
    if (!is_feasible(pars)) return false;
    x = CANDIDATE;
    current = std::move(pars);
    return true;
  }

  // Univariate item weights induced by a uniform pair subset.
  // @param GROUP_INDEX Group index.
  // @param SUBSET Drawn pair indices.
  // @param PAIR_SCALE Inverse pair inclusion probability.
  Eigen::VectorXd item_weights_for_subset(const int GROUP_INDEX, const std::vector<int> &SUBSET,
                                          const double PAIR_SCALE) const {
    const model::Structure &S = groups.structure[GROUP_INDEX];
    Eigen::VectorXd weights = Eigen::VectorXd::Zero(S.p);
    for (const int r : SUBSET) {
      weights(S.items.pair_k[r]) += 1.0;
      weights(S.items.pair_l[r]) += 1.0;
    }
    weights *= PAIR_SCALE / static_cast<double>(S.p - 1);
    return weights;
  }

  // Evaluate the stochastic negative per-unit gradient on the active draw.
  // @param PARS Group parameter matrices.
  // @param GRADIENT Output free-space gradient vector.
  bool stochastic_gradient(const std::vector<model::Matrices> &PARS, Eigen::VectorXd &GRADIENT) const {
    const std::vector<std::vector<int>> &SUBSET = *sampler.drawn;
    const double pair_scale = sampler.pair_scale;
    double ll = 0.0;
    Eigen::VectorXd user_grad = Eigen::VectorXd::Zero(groups.d);
    for (int g = 0; g < groups.ngroups; g++) {
      if (SUBSET[g].empty()) continue;
      const model::Structure &S = groups.structure[g];
      workers::PairLoglik worker(PARS[g], data[g], SUBSET[g], pairs::Order::gradient);
      reduce_pairs(worker, SUBSET[g].size());
      worker.ll *= pair_scale;
      worker.gradient *= pair_scale;
      if (data[g].ufreq.size() > 0) {
        const Eigen::VectorXd item_w = item_weights_for_subset(g, SUBSET[g], pair_scale);
        Eigen::MatrixXd empty_hess, empty_scores;
        pairs::add_univariate(PARS[g], data[g], pairs::Order::gradient, worker.ll, worker.gradient,
                              empty_hess, empty_scores, item_w);
      }
      ll += worker.ll;
      user_grad.segment(groups.parameter_offset[g], S.d_user) = PARS[g].to_user(worker.gradient);
    }
    if (!std::isfinite(ll) || !user_grad.allFinite()) return false;
    GRADIENT = -project_user(user_grad) / n_obs;
    return GRADIENT.allFinite();
  }

  // Compute and install the diagonal or block base Fisher on the active draw.
  // @param PARS Group parameter matrices.
  // @param PRECOND Preconditioner to update.
  void refresh_base_fisher(const std::vector<model::Matrices> &PARS, sa::SqnPreconditioner &PRECOND) {
    const std::vector<std::vector<int>> &SUBSET = *sampler.drawn;
    const double pair_scale = sampler.pair_scale;
    fisher_pairs += static_cast<double>(sampler.drawn_size);

    // diagonal fallback when implied variances couple blocks
    if (!can_use_blocks) {
      Eigen::VectorXd user_diag = Eigen::VectorXd::Zero(groups.d);
      for (int g = 0; g < groups.ngroups; g++) {
        if (SUBSET[g].empty()) continue;
        const model::Structure &S = groups.structure[g];
        workers::PairFisher worker(PARS[g], data[g], SUBSET[g], workers::FisherMode::diagonal);
        reduce_pairs(worker, SUBSET[g].size());
        worker.vector_out *= pair_scale;
        if (data[g].ufreq.size() > 0) {
          const Eigen::VectorXd item_w = item_weights_for_subset(g, SUBSET[g], pair_scale);
          pairs::add_univariate_fisher(PARS[g], data[g], nullptr, &worker.vector_out, nullptr, nullptr, item_w);
        }
        user_diag.segment(groups.parameter_offset[g], S.d_user) = PARS[g].to_user_diagonal(worker.vector_out);
      }
      PRECOND.set_diagonal_fisher(project_diagonal(user_diag) / n_obs);
      return;
    }

    // per-group item-block Fisher projected through K
    std::vector<std::vector<int>> all_indices;
    std::vector<Eigen::MatrixXd> all_matrices;
    for (int g = 0; g < groups.ngroups; g++) {
      const workers::BlockPartition &part = group_partitions[g];
      workers::PairFisher worker(PARS[g], data[g], SUBSET[g], workers::FisherMode::block_diagonal, nullptr, &part);
      if (!SUBSET[g].empty()) {
        reduce_pairs(worker, SUBSET[g].size());
        for (auto &blk : worker.block_out) blk *= pair_scale;
        if (data[g].ufreq.size() > 0) {
          const Eigen::VectorXd item_w = item_weights_for_subset(g, SUBSET[g], pair_scale);
          pairs::add_univariate_fisher(PARS[g], data[g], nullptr, nullptr, nullptr, nullptr, item_w,
                                       &worker.block_out, &part.block_id, &part.local_pos);
        }
      }
      const int offset = groups.parameter_offset[g];
      for (std::size_t b = 0; b < part.members.size(); b++) {
        std::vector<int> global_idx = part.members[b];
        for (int &idx : global_idx) idx += offset;
        all_indices.push_back(std::move(global_idx));
        all_matrices.push_back(worker.block_out[b] / n_obs);
      }
    }
    PRECOND.set_projected_block_fisher(all_indices, all_matrices, K_sparse);
  }

  // Evaluate the subsampled expected Fisher-vector product on the active draw.
  // @param PARS Group parameter matrices.
  // @param FREE_DIR Free-space direction vector.
  Eigen::VectorXd fisher_vector_product(const std::vector<model::Matrices> &PARS,
                                        const Eigen::VectorXd &FREE_DIR) {
    const std::vector<std::vector<int>> &SUBSET = *sampler.drawn;
    const double pair_scale = sampler.pair_scale;
    fisher_pairs += static_cast<double>(sampler.drawn_size);
    const Eigen::VectorXd user_dir = expand_direction(FREE_DIR);
    Eigen::VectorXd user_out = Eigen::VectorXd::Zero(groups.d);
    for (int g = 0; g < groups.ngroups; g++) {
      if (SUBSET[g].empty()) continue;
      const model::Structure &S = groups.structure[g];
      const Eigen::VectorXd internal_dir = PARS[g].from_user(user_dir.segment(groups.parameter_offset[g], S.d_user));
      workers::PairFisher worker(PARS[g], data[g], SUBSET[g], workers::FisherMode::matvec, &internal_dir);
      reduce_pairs(worker, SUBSET[g].size());
      worker.vector_out *= pair_scale;
      if (data[g].ufreq.size() > 0) {
        const Eigen::VectorXd item_w = item_weights_for_subset(g, SUBSET[g], pair_scale);
        pairs::add_univariate_fisher(PARS[g], data[g], nullptr, nullptr, &internal_dir, &worker.vector_out, item_w);
      }
      user_out.segment(groups.parameter_offset[g], S.d_user) = PARS[g].to_user(worker.vector_out);
    }
    return project_user(user_out) / n_obs;
  }

  // Build one group's analytic factor-scale tangent for factor H.
  // @param G Group index.
  // @param H Factor index.
  // @param PARS Group parameter matrices.
  // @param USER_VEC User-space parameter vector.
  // @param USER_DIR Output tangent vector in user space.
  bool build_group_scale_tangent(const int G, const int H, const std::vector<model::Matrices> &PARS,
                                 const Eigen::VectorXd &USER_VEC, Eigen::VectorXd &USER_DIR) const {
    const model::Structure &S = groups.structure[G];
    const int offset = groups.parameter_offset[G];
    int logsd_user = -1;
    for (int v = 0; v < S.nvar; v++) {
      if (S.logsd_factor[v] == H) {
        logsd_user = S.ext_to_user[S.first.logsd + v];
        break;
      }
    }
    if (logsd_user < 0) return false;

    bool has_free_loading = false;
    for (int k = 0; k < S.p && !has_free_loading; k++) {
      for (std::size_t a = 0; a < S.lambda_index[k].size(); a++) {
        if (S.lambda_factor[k][a] == H && S.ext_to_user[S.lambda_index[k][a]] >= 0) {
          has_free_loading = true;
          break;
        }
      }
    }
    if (!has_free_loading) return false;

    // scale logsd, free loadings and marker thresholds
    USER_DIR(offset + logsd_user) = 1.0;
    for (int k = 0; k < S.p; k++) {
      for (std::size_t a = 0; a < S.lambda_index[k].size(); a++) {
        if (S.lambda_factor[k][a] != H) continue;
        const int u_idx = S.ext_to_user[S.lambda_index[k][a]];
        if (u_idx >= 0) USER_DIR(offset + u_idx) = -USER_VEC(offset + u_idx);
      }
      if (S.rsd[k] && !std::isnan(S.lambda(k, H)) && S.lambda(k, H) != 0.0) {
        const double tot_var = PARS[G].common_var(k) + PARS[G].residual_var(k);
        if (tot_var > 1e-12) {
          const double scale_sens = PARS[G].common_var(k) / tot_var;
          const int tk = S.items.tau_offset(k);
          for (int c = 0; c < S.items.cat(k) - 1; c++) {
            const int u_idx = S.ext_to_user[tk + c];
            if (u_idx >= 0) USER_DIR(offset + u_idx) = scale_sens * USER_VEC(offset + u_idx);
          }
        }
      }
    }
    // scale direct covariances, regressions, means and covariate effects
    if (S.latcov == model::LatCov::direct) {
      for (int c = 0; c < S.ncorr; c++) {
        if (S.corr_row[c] != H && S.corr_col[c] != H) continue;
        const int u_idx = S.ext_to_user[S.first.corr + c];
        if (u_idx >= 0) USER_DIR(offset + u_idx) = USER_VEC(offset + u_idx);
      }
    }
    for (int b = 0; b < S.nreg; b++) {
      const int u_idx = S.ext_to_user[S.first.beta + b];
      if (u_idx < 0) continue;
      if (S.beta_row[b] == H) USER_DIR(offset + u_idx) += USER_VEC(offset + u_idx);
      if (S.beta_col[b] == H) USER_DIR(offset + u_idx) -= USER_VEC(offset + u_idx);
    }
    for (int a = 0; a < S.nmean; a++) {
      if (S.alpha_factor[a] != H) continue;
      const int u_idx = S.ext_to_user[S.first.alpha + a];
      if (u_idx >= 0) USER_DIR(offset + u_idx) = USER_VEC(offset + u_idx);
    }
    for (int a = 0; a < S.ngam; a++) {
      if (S.gamma_factor[a] != H) continue;
      const int u_idx = S.ext_to_user[S.first.gamma + a];
      if (u_idx >= 0) USER_DIR(offset + u_idx) = USER_VEC(offset + u_idx);
    }
    return true;
  }

  // Seed pinned analytic factor-scale pairs into PRECOND using the active draw.
  // @param FREE_VEC Free-space point matching PARS.
  // @param PARS Group parameter matrices.
  // @param PRECOND Preconditioner to update.
  void seed_factor_scale_pairs(const Eigen::VectorXd &FREE_VEC, const std::vector<model::Matrices> &PARS,
                               sa::SqnPreconditioner &PRECOND) {
    if (PRECOND.memory <= 0) return;
    const Eigen::VectorXd user_vec = expand(FREE_VEC);
    std::set<int> pooled_candidates;
    // project tangent to free space and store pinned curvature pair
    auto try_seed = [&](const Eigen::VectorXd &user_dir) {
      Eigen::VectorXd free_dir;
      if (!project_tangent(user_dir, free_dir) || free_dir.squaredNorm() <= 1e-24) return false;
      PRECOND.push(free_dir, fisher_vector_product(PARS, free_dir), true);
      return true;
    };

    // per-group tangents
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Structure &S = groups.structure[g];
      for (int v = 0; v < S.nvar; v++) {
        const int h = S.logsd_factor[v];
        Eigen::VectorXd user_dir = Eigen::VectorXd::Zero(groups.d);
        if (!build_group_scale_tangent(g, h, PARS, user_vec, user_dir)) continue;
        if (!try_seed(user_dir) && groups.ngroups > 1) pooled_candidates.insert(h);
      }
    }

    // pooled multi-group tangents when K ties loadings across groups
    for (const int h : pooled_candidates) {
      Eigen::VectorXd pooled_dir = Eigen::VectorXd::Zero(groups.d);
      int count = 0;
      for (int g = 0; g < groups.ngroups; g++) {
        if (h < groups.structure[g].q && build_group_scale_tangent(g, h, PARS, user_vec, pooled_dir)) {
          count++;
        }
      }
      if (count >= 2) try_seed(pooled_dir);
    }
  }

  // Invert the damped full expected Fisher matrix for SA-QN.
  // @param PARS Group parameter matrices.
  // @param DAMPING Initial relative diagonal damping.
  // @param INV_FISHER Output inverse Fisher matrix.
  bool full_fisher_inverse(const std::vector<model::Matrices> &PARS, const double DAMPING,
                           Eigen::MatrixXd &INV_FISHER) const {
    Eigen::MatrixXd user_fisher = Eigen::MatrixXd::Zero(groups.d, groups.d);
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Structure &S = groups.structure[g];
      workers::PairFisher worker(PARS[g], data[g], sampler.all_pairs[g], workers::FisherMode::matrix);
      reduce_pairs(worker, sampler.all_pairs[g].size());
      if (data[g].ufreq.size() > 0) {
        pairs::add_univariate_fisher(PARS[g], data[g], &worker.fisher, nullptr, nullptr, nullptr);
      }
      user_fisher.block(groups.parameter_offset[g], groups.parameter_offset[g], S.d_user, S.d_user) =
        PARS[g].to_user_symmetric(worker.fisher) / n_obs;
    }
    Eigen::MatrixXd fisher = constrained ? Eigen::MatrixXd(K_sparse.transpose() * user_fisher * K_sparse) : user_fisher;
    if (!fisher.allFinite()) return false;
    return sa::invert_damped_spd(fisher, INV_FISHER, std::max(DAMPING, 1e-10));
  }

  // Append one point to the optimisation path, overwriting same-iter entries.
  // @param FREE_VEC Free-space parameter vector.
  // @param PHASE Current SA phase.
  void record_path(const Eigen::VectorXd &FREE_VEC, const SaPhase PHASE) {
    if (!path_iter.empty() && path_iter.back() == iter) {
      path_vector.back() = expand(FREE_VEC);
      return;
    }
    path_vector.push_back(expand(FREE_VEC));
    path_iter.push_back(iter);
    path_phase.push_back(static_cast<int>(PHASE));
    if (verbose) {
      Rcpp::Rcout << phase_label(PHASE) << " | iteration " << iter << "\n";
    }
  }

  // Take one SA step on fresh pairs, halving until feasible.
  // @param PRECOND Active gain matrix.
  // @param STEP_SIZE Step size for this iteration.
  // @param MAX_STEP Optional infinity-norm cap, zero disables capping.
  bool take_step(const sa::SqnPreconditioner &PRECOND, const double STEP_SIZE, const double MAX_STEP = 0.0) {
    iter++;
    sampler.draw_subset(batch_size);
    Eigen::VectorXd grad;
    if (!stochastic_gradient(current, grad)) {
      skipped++;
      return true;
    }
    Eigen::VectorXd step = STEP_SIZE * PRECOND.apply(grad);
    if (!step.allFinite()) {
      skipped++;
      return true;
    }
    if (MAX_STEP > 0.0) {
      const double max_abs = step.lpNorm<Eigen::Infinity>();
      if (max_abs > MAX_STEP) step *= (MAX_STEP / max_abs);
    }
    for (int attempt = 0; attempt < MAX_BACKTRACK_HALVINGS; attempt++) {
      if (move_to(x - step)) {
        if (attempt > 0) halved_steps++;
        return false;
      }
      step *= 0.5;
      rejections++;
    }
    skipped++;
    return true;
  }
};

}  // namespace

// Run pairwise SA with SQN burn-in and batch-means stopped averaging.
// @param START Starting free-space parameter vector.
// @param K Linear constraint matrix.
// @param C Linear constraint offset.
// @param MODEL Model specification list.
// @param DATA Group data list.
// @param CONFIG SA configuration list.
// [[Rcpp::export]]
Rcpp::List cpp_sa(
    const Eigen::Map<Eigen::VectorXd> START,
    const Eigen::Map<Eigen::MatrixXd> K,
    const Eigen::Map<Eigen::VectorXd> C,
    const Rcpp::List MODEL,
    const Rcpp::List DATA,
    const Rcpp::List CONFIG
) {
  // unpack configuration
  const int pairs_per_iter = cfg_require<int>(CONFIG, "pairs_per_iteration");
  const double alpha = cfg_require<double>(CONFIG, "alpha");
  const int burn_iters_in = cfg_optional_int(CONFIG, "burn_iterations");
  const int burn_units_in = cfg_require<int>(CONFIG, "burn_units");
  const bool cap_burn_passes = cfg_require<bool>(CONFIG, "cap_burn_passes");
  const double max_burn_step = cfg_require<double>(CONFIG, "max_burn_step");
  const int sqn_memory = cfg_require<int>(CONFIG, "sqn_memory");
  const bool qn_inverse = cfg_require<bool>(CONFIG, "qn_inverse");
  const bool compute_fisher_inv = cfg_require<bool>(CONFIG, "compute_fisher_inverse");
  const int seed = cfg_require<int>(CONFIG, "seed");
  const bool verbose = cfg_require<bool>(CONFIG, "verbose");

  const double fisher_damping = compute_fisher_inv
    ? cfg_require<double>(CONFIG, "fisher_damping")
    : NA_REAL;

  const int avg_iters_in = qn_inverse ? 0 : cfg_optional_int(CONFIG, "average_iterations");
  if (avg_iters_in != -1 && avg_iters_in < 0) {
    Rcpp::stop("average_iterations must be NULL or non-negative.");
  }
  const bool run_averaging = !qn_inverse && avg_iters_in != 0;
  const bool fixed_avg = run_averaging && avg_iters_in > 0;
  const int max_avg_units = (run_averaging && !fixed_avg)
    ? cfg_require<int>(CONFIG, "max_average_units")
    : 0;
  const double tol = run_averaging ? cfg_require<double>(CONFIG, "tol") : NA_REAL;
  const double decay = run_averaging ? cfg_require<double>(CONFIG, "decay") : NA_REAL;

  if (!std::isfinite(alpha) || alpha <= 0.0 || alpha >= 1.0) {
    Rcpp::stop("alpha must be strictly between 0 and 1.");
  }
  if (pairs_per_iter < 1) {
    Rcpp::stop("pairs_per_iteration must be at least 1.");
  }
  if (burn_iters_in != -1 && burn_iters_in < 1) {
    Rcpp::stop("burn_iterations must be NULL or at least 1.");
  }
  if (burn_units_in < 1) {
    Rcpp::stop("burn_units must be at least 1.");
  }
  if (sqn_memory < 0) {
    Rcpp::stop("sqn_memory must be non-negative.");
  }
  if (!std::isfinite(max_burn_step) || max_burn_step <= 0.0) {
    Rcpp::stop("max_burn_step must be a positive finite number.");
  }
  if (run_averaging && !fixed_avg && max_avg_units < 1) {
    Rcpp::stop("max_average_units must be at least 1.");
  }
  if (run_averaging && (!std::isfinite(tol) || tol <= 0.0)) {
    Rcpp::stop("tol must be a positive finite number.");
  }
  if (run_averaging && (!std::isfinite(decay) || decay <= 0.5 || decay >= 1.0)) {
    Rcpp::stop("decay must be strictly between 0.5 and 1.");
  }
  if (compute_fisher_inv && (!std::isfinite(fisher_damping) || fisher_damping <= 0.0)) {
    Rcpp::stop("fisher_damping must be a positive finite number.");
  }
  if (START.size() <= 0) {
    Rcpp::stop("START must have at least one free parameter.");
  }

  model::Groups groups(MODEL, DATA);
  if (groups.npairs <= 0) {
    Rcpp::stop("Model has no item pairs.");
  }
  if (groups.n <= 0.0) {
    Rcpp::stop("Data has no observations.");
  }
  if (K.size() > 0) {
    if (K.rows() != groups.d || K.cols() != START.size() || C.size() != groups.d) {
      Rcpp::stop("Constraint dimensions of K and C do not match model and START.");
    }
  } else if (START.size() != groups.d) {
    Rcpp::stop("START length does not match model dimension.");
  }

  SaEngine engine(std::move(groups), START, K, C, DATA, pairs_per_iter, seed, verbose);
  if (!engine.move_to(START)) Rcpp::stop("The starting values are outside the parameter space.");
  engine.record_path(engine.x, SaPhase::start);

  // step size, effective Newton step w, and phase lengths
  const int m = engine.min_support;
  const double cov_ratio = std::min(1.0, static_cast<double>(engine.batch_size) * static_cast<double>(m) /
                                           static_cast<double>(engine.groups.npairs));
  const double eta0 = alpha * cov_ratio;
  const int unit_steps = safe_ceil_int(1.0 / eta0);

  int burn_iters = burn_iters_in > 0
    ? std::min(burn_iters_in, MAX_AUTO_ITERS)
    : safe_ceil_int(static_cast<double>(burn_units_in) * static_cast<double>(unit_steps));
  if (burn_iters_in <= 0 && cap_burn_passes) {
    const double cap_blocks = std::max(4.0, std::floor(10.0 * static_cast<double>(engine.epoch_length) /
                                                       static_cast<double>(unit_steps)));
    const int saqn_cap = safe_ceil_int(cap_blocks * static_cast<double>(unit_steps));
    burn_iters = std::min(burn_iters, saqn_cap);
  }

  const int b_0 = std::min(engine.groups.npairs,
                           safe_ceil_int(static_cast<double>(BASE_FISHER_TARGET_HITS) *
                                         static_cast<double>(engine.groups.npairs) /
                                         static_cast<double>(m)));
  const int b_F = static_cast<int>(std::min<long long>(
    engine.groups.npairs, static_cast<long long>(CURVATURE_BATCH_MULT) * engine.batch_size));

  const int n_burn_blocks = std::max(1, burn_iters / unit_steps);
  const int burn_record_stride = std::max(1, n_burn_blocks / 80) * unit_steps;
  const int warmup_iters = (burn_iters >= 4 * unit_steps)
    ? ((burn_iters / (2 * unit_steps)) * unit_steps)
    : burn_iters;
  const int sqn_iters = burn_iters - warmup_iters;

  sa::SqnPreconditioner precond(sqn_memory, engine.df);
  // draw b_0 pairs and rebuild base Fisher and pinned scale pairs
  auto refresh_gain = [&](const Eigen::VectorXd &pt, const std::vector<model::Matrices> &pars) {
    engine.sampler.draw_subset(b_0);
    engine.refresh_base_fisher(pars, precond);
    precond.clear_pinned_pairs();
    engine.seed_factor_scale_pairs(pt, pars, precond);
  };

  Eigen::VectorXd block_mean = Eigen::VectorXd::Zero(engine.df);
  Eigen::VectorXd prev_block_mean = Eigen::VectorXd::Zero(engine.df);
  int block_count = 0;
  bool has_prev_block = false;

  // run one burn-in phase and optionally push Byrd SQN curvature pairs
  auto run_burn_phase = [&](const int start_k, const int end_k, const SaPhase phase, const bool push_sqn) {
    for (int k = start_k; k <= end_k; k++) {
      engine.take_step(precond, eta0, max_burn_step);
      block_count++;
      block_mean += (engine.x - block_mean) / static_cast<double>(block_count);

      if (k % unit_steps == 0) {
        Rcpp::checkUserInterrupt();
        const Eigen::VectorXd eval_pt = engine.ensure_feasible(block_mean, engine.x);
        if (push_sqn && has_prev_block && sqn_memory > 0) {
          const Eigen::VectorXd s_vec = eval_pt - prev_block_mean;
          if (s_vec.squaredNorm() > 1e-24) {
            const std::vector<model::Matrices> eval_pars = engine.groups.matrices(engine.expand(eval_pt));
            engine.sampler.draw_subset(b_F);
            precond.push(s_vec, engine.fisher_vector_product(eval_pars, s_vec), false);
          }
        }
        prev_block_mean = eval_pt;
        has_prev_block = true;
        block_mean.setZero();
        block_count = 0;
        if (k % burn_record_stride == 0 || k == end_k) {
          engine.record_path(prev_block_mean, phase);
        }
      } else if (k % 64 == 0) {
        Rcpp::checkUserInterrupt();
      }
    }
  };

  // Phase 1 (Burn-in, warm-up)
  const Clock::time_point warmup_start = Clock::now();
  refresh_gain(engine.x, engine.current);
  run_burn_phase(1, warmup_iters, SaPhase::warmup, false);
  if (sqn_iters > 0) {
    const std::vector<model::Matrices> basin_pars = engine.groups.matrices(engine.expand(prev_block_mean));
    refresh_gain(prev_block_mean, basin_pars);
  }
  const double warmup_fisher_pairs = engine.fisher_pairs;
  const double t_warmup = SaEngine::elapsed_seconds(warmup_start);

  // Phase 2 (Burn-in, SQN)
  double sqn_fisher_pairs = 0.0;
  double t_sqn = 0.0;
  if (sqn_iters > 0) {
    const Clock::time_point sqn_start = Clock::now();
    run_burn_phase(warmup_iters + 1, burn_iters, SaPhase::sqn, true);
    sqn_fisher_pairs = engine.fisher_pairs - warmup_fisher_pairs;
    t_sqn = SaEngine::elapsed_seconds(sqn_start);
  }

  // move to final block mean theta^(2) and freeze gain G^(2)
  const Eigen::VectorXd &target = (!has_prev_block || (block_count > 0 && block_count >= unit_steps / 2))
    ? block_mean
    : prev_block_mean;
  engine.move_to(engine.ensure_feasible(target, engine.x));
  engine.record_path(engine.x, sqn_iters > 0 ? SaPhase::sqn : SaPhase::warmup);

  precond.freeze();
  const Eigen::VectorXd x_burn = engine.x;
  const Eigen::VectorXd frozen_diag = precond.diagonal();
  const Eigen::VectorXd naive_se = (frozen_diag / engine.n_obs).cwiseSqrt();

  // optional SA-QN starting inverse
  Eigen::MatrixXd inv_fisher;
  bool fisher_computed = false;
  double t_fisher = 0.0;
  if (qn_inverse) {
    const Clock::time_point fisher_start = Clock::now();
    if (compute_fisher_inv) {
      fisher_computed = engine.full_fisher_inverse(engine.current, fisher_damping, inv_fisher);
    }
    if (!fisher_computed) {
      inv_fisher = precond.to_dense();
      if (!inv_fisher.allFinite() || Eigen::LLT<Eigen::MatrixXd>(inv_fisher).info() != Eigen::Success) {
        inv_fisher.resize(0, 0);
      }
    }
    t_fisher = SaEngine::elapsed_seconds(fisher_start);
  }

  // Phase 3 (Averaging)
  const int skipped_before_avg = engine.skipped;
  const int rejections_before_avg = engine.rejections;
  const int halved_before_avg = engine.halved_steps;

  const int max_avg_iters = !run_averaging
    ? 0
    : (fixed_avg
       ? std::min(avg_iters_in, MAX_AUTO_ITERS)
       : safe_ceil_int(static_cast<double>(max_avg_units) * static_cast<double>(unit_steps)));

  Eigen::VectorXd avg = engine.x;
  Eigen::VectorXd avg_delta_sum = Eigen::VectorXd::Zero(engine.df);
  int averaged = 0;
  sa::StopEvaluation bm_eval;
  bool bm_stopped = false;
  bool bm_capped = false;

  const Clock::time_point avg_start = Clock::now();
  if (run_averaging && max_avg_iters > 0) {
    sa::BatchMeansStopper stopper(engine.df, x_burn, naive_se, tol, unit_steps, decay,
                                  BM_MIN_BATCHES, BM_SCALE_C, BM_INIT_MULT);
    const double burn_units = std::max(1.0, static_cast<double>(burn_iters) / static_cast<double>(unit_steps));
    const double decay_scale = eta0 / burn_units;
    for (int s = 1; s <= max_avg_iters; s++) {
      const double step_size = eta0 * std::pow(1.0 + decay_scale * static_cast<double>(s), -decay);
      const bool step_skipped = engine.take_step(precond, step_size);
      averaged = s;
      avg_delta_sum.noalias() += engine.x - x_burn;

      const bool batch_closed = stopper.add(engine.x, step_skipped);
      if (batch_closed || (stopper.batch_size >= 2 && stopper.cur_count == stopper.batch_size / 2)) {
        const Eigen::VectorXd avg_cur = engine.ensure_feasible(x_burn + avg_delta_sum / static_cast<double>(s), engine.x);
        engine.record_path(avg_cur, SaPhase::averaging);
      }
      if (batch_closed) {
        Rcpp::checkUserInterrupt();
        if (!fixed_avg && stopper.should_check() && stopper.evaluate().met) {
          bm_stopped = true;
          break;
        }
      } else if (s % 64 == 0) {
        Rcpp::checkUserInterrupt();
      }
    }
    if (!bm_stopped) {
      bm_capped = !fixed_avg;
      stopper.evaluate();
    }
    bm_eval = stopper.last_eval;
    avg = engine.ensure_feasible(x_burn + avg_delta_sum / static_cast<double>(averaged), engine.x);
    engine.record_path(avg, SaPhase::averaging);
  }
  const double t_avg = SaEngine::elapsed_seconds(avg_start);

  // package outputs
  const std::string gain_name = fisher_computed
    ? "fisher"
    : (precond.total_pairs() == 0 ? (precond.use_blocks ? "block_fisher" : "diagonal_fisher") : "sqn");

  const double total_passes = (static_cast<double>(engine.iter) * static_cast<double>(engine.batch_size) +
                               engine.fisher_pairs) / static_cast<double>(engine.groups.npairs);

  return Rcpp::List::create(
    Rcpp::Named("parameter_vector") = engine.expand(avg),
    Rcpp::Named("epoch_length") = engine.epoch_length,
    Rcpp::Named("pairs_per_iteration") = engine.batch_size,
    Rcpp::Named("min_support") = m,
    Rcpp::Named("eta0") = eta0,
    Rcpp::Named("warmup_iterations") = warmup_iters,
    Rcpp::Named("sqn_iterations") = sqn_iters,
    Rcpp::Named("burn_iterations") = burn_iters,
    Rcpp::Named("averaged") = averaged,
    Rcpp::Named("iterations") = engine.iter,
    Rcpp::Named("total_passes") = total_passes,
    Rcpp::Named("warmup_fisher_pairs") = warmup_fisher_pairs,
    Rcpp::Named("sqn_fisher_pairs") = sqn_fisher_pairs,
    Rcpp::Named("sqn_pairs") = static_cast<int>(precond.pairs.size()),
    Rcpp::Named("pinned_pairs") = static_cast<int>(precond.pinned_pairs.size()),
    Rcpp::Named("sqn_accepted") = precond.n_accepted,
    Rcpp::Named("sqn_skipped") = precond.n_skipped,
    Rcpp::Named("gain") = gain_name,
    Rcpp::Named("naive_se") = naive_se,
    Rcpp::Named("fisher_computed") = fisher_computed,
    Rcpp::Named("invh") = inv_fisher,
    Rcpp::Named("batch_means") = Rcpp::List::create(
      Rcpp::Named("batches") = bm_eval.batches,
      Rcpp::Named("batch_size") = bm_eval.batch_size,
      Rcpp::Named("ratio") = bm_eval.ratio,
      Rcpp::Named("tol") = tol,
      Rcpp::Named("stopped") = bm_stopped,
      Rcpp::Named("capped") = bm_capped,
      Rcpp::Named("fixed") = fixed_avg
    ),
    Rcpp::Named("rejections") = engine.rejections,
    Rcpp::Named("rejections_averaging") = engine.rejections - rejections_before_avg,
    Rcpp::Named("skipped_averaging") = engine.skipped - skipped_before_avg,
    Rcpp::Named("halved_averaging") = engine.halved_steps - halved_before_avg,
    Rcpp::Named("path") = Rcpp::List::create(
      Rcpp::Named("iter") = engine.path_iter,
      Rcpp::Named("phase") = engine.path_phase,
      Rcpp::Named("parameter_vector") = engine.path_vector
    ),
    Rcpp::Named("time") = Rcpp::NumericVector::create(
      Rcpp::Named("warmup") = t_warmup,
      Rcpp::Named("sqn") = t_sqn,
      Rcpp::Named("fisher") = t_fisher,
      Rcpp::Named("averaging") = t_avg
    )
  );
}
