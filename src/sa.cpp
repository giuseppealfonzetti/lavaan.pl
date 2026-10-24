#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <numeric>
#include <random>
#include <vector>

#include "workers.h"

namespace {

// pair, backtracking and block-size limits
constexpr int PARALLEL_PAIR_THRESHOLD = 8;
constexpr int MAX_BACKTRACK_HALVINGS = 20;
constexpr int MAX_LATENT_BLOCK_SIZE = 40;
// feasibility bounds
constexpr double MAX_IMPLIED_CORR = 1.0 - 1e-9;
constexpr double MIN_POSITIVE_SCALE = 1e-6;
constexpr double MAX_POSITIVE_SCALE = 1e6;
// curvature floors and damping
constexpr double CURVATURE_SKIP_RATIO = 1e-3;
constexpr double DEFAULT_CURVATURE_FLOOR = 1e-6;
constexpr double BLOCK_FISHER_DAMPING = 1e-4;

// wall clock for the phase timings
using Clock = std::chrono::steady_clock;

// Phase codes in the recorded path.
enum class SaPhase { start = 0, burn_in = 1, fisher = 2, averaging = 3 };

// Curvature pair of the limited-memory gain, with 1 / (step' Fisher step).
struct CurvaturePair {
  Eigen::VectorXd step;
  Eigen::VectorXd curvature_step;
  double inv_dot = 0.0;
};

// Fisher block of the base gain, its parameters, curvature and inverse.
struct PreconditionerBlock {
  std::vector<int> indices;
  Eigen::MatrixXd curvature;
  Eigen::MatrixXd inverse;
};

// Run a pair worker, in parallel from PARALLEL_PAIR_THRESHOLD pairs on.
// @param worker Pair worker.
// @param NPAIRS Number of pairs.
template <class Worker>
void reduce_pairs(Worker &worker, const std::size_t NPAIRS) {
  if (static_cast<int>(NPAIRS) >= PARALLEL_PAIR_THRESHOLD) {
    RcppParallel::parallelReduce(0, NPAIRS, worker, 4);
  } else {
    worker(0, NPAIRS);
  }
}

// Fisher blocks of a group, one per item, the latent block, then singletons.
// @param S Group layout.
workers::BlockPartition build_group_partition(const model::Structure &S) {
  workers::BlockPartition part;
  part.block_id.assign(S.d, -1);
  part.local_pos.assign(S.d, -1);

  // add a block of the parameters not yet assigned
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

  // item blocks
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

  // latent block, when small enough
  std::vector<int> latent_pars;
  for (int i = 0; i < S.ncorr; i++) latent_pars.push_back(S.first.corr + i);
  for (int i = 0; i < S.nvar; i++) latent_pars.push_back(S.first.logsd + i);
  for (int i = 0; i < S.nreg; i++) latent_pars.push_back(S.first.beta + i);
  for (int i = 0; i < S.nmean; i++) latent_pars.push_back(S.first.alpha + i);
  for (int i = 0; i < S.ngam; i++) latent_pars.push_back(S.first.gamma + i);
  if (static_cast<int>(latent_pars.size()) <= MAX_LATENT_BLOCK_SIZE) {
    add_block(latent_pars);
  }

  // leftover parameters alone
  for (int i = 0; i < S.d; i++) {
    if (part.block_id[i] < 0) add_block({i});
  }
  return part;
}

// Limited-memory quasi-Newton gain on a diagonal or block Fisher base.
struct LimitedMemoryPreconditioner {
  // pairs kept and dimension
  int memory = 15;
  int dim = 0;
  // base gain and curvature, diagonal or in blocks
  bool use_blocks = false;
  Eigen::VectorXd base_diag;
  Eigen::VectorXd base_curv;
  std::vector<PreconditionerBlock> blocks;
  // curvature pairs, oldest first
  std::deque<CurvaturePair> pairs;

  // Preconditioner with a unit base and no pairs.
  // @param MEMORY Curvature pairs kept.
  // @param DIM Free parameters.
  explicit LimitedMemoryPreconditioner(const int MEMORY, const int DIM)
    : memory(std::max(0, MEMORY)),
      dim(DIM),
      base_diag(Eigen::VectorXd::Ones(DIM)),
      base_curv(Eigen::VectorXd::Ones(DIM)) {}

  // Diagonal base from the floored Fisher diagonal.
  // @param DIAG_FISHER Fisher diagonal per observation.
  void set_diagonal_fisher(const Eigen::VectorXd &DIAG_FISHER) {
    use_blocks = false;
    blocks.clear();
    const double max_curv = DIAG_FISHER.allFinite() ? DIAG_FISHER.maxCoeff() : 0.0;
    if (max_curv <= 0.0) {
      base_curv.setOnes(dim);
      base_diag.setOnes(dim);
      return;
    }
    const double floor_curv = std::max(DEFAULT_CURVATURE_FLOOR, 1e-4 * max_curv);
    base_curv = DIAG_FISHER.cwiseMax(floor_curv);
    base_diag = base_curv.cwiseInverse();
  }

  // Block base, each block damped until it factors.
  // @param BLOCK_INDICES Parameters of each block.
  // @param BLOCK_MATRICES Fisher block per observation.
  void set_block_fisher(const std::vector<std::vector<int>> &BLOCK_INDICES,
                        const std::vector<Eigen::MatrixXd> &BLOCK_MATRICES) {
    // largest diagonal, a unit base without curvature
    double max_diag = 0.0;
    for (const auto &M : BLOCK_MATRICES) {
      if (M.size() > 0 && M.allFinite()) max_diag = std::max(max_diag, M.diagonal().maxCoeff());
    }
    if (max_diag <= 0.0) {
      set_diagonal_fisher(Eigen::VectorXd::Zero(dim));
      return;
    }
    const double floor_curv = std::max(DEFAULT_CURVATURE_FLOOR, 1e-4 * max_diag);
    use_blocks = true;
    blocks.clear();
    blocks.reserve(BLOCK_INDICES.size());

    // symmetrise and damp until Cholesky works, else the diagonal
    for (std::size_t b = 0; b < BLOCK_INDICES.size(); b++) {
      const int sz = static_cast<int>(BLOCK_INDICES[b].size());
      Eigen::MatrixXd B = 0.5 * (BLOCK_MATRICES[b] + BLOCK_MATRICES[b].transpose());
      const Eigen::VectorXd diag_ref = B.diagonal().cwiseAbs().cwiseMax(floor_curv);
      Eigen::MatrixXd inv_B;
      bool factored = false;
      double damp = BLOCK_FISHER_DAMPING;
      for (int attempt = 0; attempt < 6; attempt++) {
        Eigen::MatrixXd damped = B;
        damped.diagonal() = damped.diagonal().cwiseMax(floor_curv) + damp * diag_ref;
        Eigen::LLT<Eigen::MatrixXd> llt(damped);
        if (llt.info() == Eigen::Success) {
          inv_B = llt.solve(Eigen::MatrixXd::Identity(sz, sz));
          if (inv_B.allFinite()) {
            B = std::move(damped);
            inv_B = 0.5 * (inv_B + inv_B.transpose());
            factored = true;
            break;
          }
        }
        damp *= 10.0;
      }
      if (!factored) {
        B = diag_ref.asDiagonal();
        inv_B = diag_ref.cwiseInverse().asDiagonal();
      }
      blocks.push_back(PreconditionerBlock{BLOCK_INDICES[b], std::move(B), std::move(inv_B)});
    }
  }

  // Base gain, or base curvature, times a vector.
  // @param V Vector.
  // @param CURV Curvature instead of gain.
  Eigen::VectorXd apply_base(const Eigen::VectorXd &V, const bool CURV = false) const {
    if (!use_blocks) return (CURV ? base_curv : base_diag).cwiseProduct(V);
    Eigen::VectorXd out = Eigen::VectorXd::Zero(dim);
    for (const auto &blk : blocks) {
      const Eigen::MatrixXd &M = CURV ? blk.curvature : blk.inverse;
      const int sz = static_cast<int>(blk.indices.size());
      if (sz == 1) {
        const int idx = blk.indices[0];
        out(idx) = M(0, 0) * V(idx);
      } else {
        Eigen::VectorXd sub(sz);
        for (int i = 0; i < sz; i++) sub(i) = V(blk.indices[i]);
        const Eigen::VectorXd prod = M * sub;
        for (int i = 0; i < sz; i++) out(blk.indices[i]) = prod(i);
      }
    }
    return out;
  }

  // Store a curvature pair unless its curvature is too small.
  // @param STEP Parameter step.
  // @param FISHER_STEP Fisher times STEP.
  void push(const Eigen::VectorXd &STEP, const Eigen::VectorXd &FISHER_STEP) {
    if (memory <= 0 || !STEP.allFinite() || !FISHER_STEP.allFinite()) return;
    if (STEP.squaredNorm() <= 1e-24) return;

    const Eigen::VectorXd base_s = apply_base(STEP, true);
    const double s_b_s = STEP.dot(base_s);
    if (!std::isfinite(s_b_s) || s_b_s <= 1e-24) return;

    const double sy = STEP.dot(FISHER_STEP);
    if (!std::isfinite(sy) || sy < CURVATURE_SKIP_RATIO * s_b_s) return;

    if (static_cast<int>(pairs.size()) >= memory) pairs.pop_front();
    pairs.push_back(CurvaturePair{STEP, FISHER_STEP, 1.0 / sy});
  }

  // Gain times a gradient by the two-loop recursion.
  // @param GRADIENT Gradient.
  Eigen::VectorXd apply(const Eigen::VectorXd &GRADIENT) const {
    const int k = static_cast<int>(pairs.size());
    if (k == 0) return apply_base(GRADIENT);

    Eigen::VectorXd q = GRADIENT;
    std::vector<double> alpha(k);
    for (int i = k - 1; i >= 0; i--) {
      alpha[i] = pairs[i].inv_dot * pairs[i].step.dot(q);
      q.noalias() -= alpha[i] * pairs[i].curvature_step;
    }
    Eigen::VectorXd r = apply_base(q);
    for (int i = 0; i < k; i++) {
      const double beta = pairs[i].inv_dot * pairs[i].curvature_step.dot(r);
      r.noalias() += (alpha[i] - beta) * pairs[i].step;
    }
    return r;
  }
};

// Draws of pairs without replacement across groups.
struct PairSampler {
  const model::Groups &groups;
  std::mt19937 rng;
  // partially shuffled global pairs
  std::vector<int> pool;
  // all pairs and the drawn subset per group, the last draw and its scale
  std::vector<std::vector<int>> all_pairs;
  std::vector<std::vector<int>> subset;
  const std::vector<std::vector<int>> *drawn = nullptr;
  double pair_scale = 1.0;

  // Sampler over all pairs of GROUPS.
  // @param GROUPS Model groups.
  // @param SEED Random seed.
  PairSampler(const model::Groups &GROUPS, const int SEED)
    : groups(GROUPS),
      rng(SEED),
      pool(GROUPS.npairs),
      all_pairs(GROUPS.ngroups),
      subset(GROUPS.ngroups) {
    std::iota(pool.begin(), pool.end(), 0);
    for (int g = 0; g < groups.ngroups; g++) {
      all_pairs[g].resize(groups.structure[g].items.npairs);
      std::iota(all_pairs[g].begin(), all_pairs[g].end(), 0);
    }
  }

  // Draw COUNT pairs, all of them when COUNT reaches the total.
  // @param COUNT Pairs to draw.
  void draw_subset(const int COUNT) {
    const int size = std::min(COUNT, groups.npairs);
    pair_scale = static_cast<double>(groups.npairs) / static_cast<double>(size);
    if (size == groups.npairs) {
      drawn = &all_pairs;
      return;
    }
    for (int g = 0; g < groups.ngroups; g++) subset[g].clear();
    for (int i = 0; i < size; i++) {
      std::uniform_int_distribution<int> dist(i, groups.npairs - 1);
      std::swap(pool[i], pool[dist(rng)]);
      const int global_pair = pool[i];
      int g = groups.ngroups - 1;
      while (groups.pair_offset[g] > global_pair) g--;
      subset[g].push_back(global_pair - groups.pair_offset[g]);
    }
    drawn = &subset;
  }
};

// Stochastic approximation state, objective pieces and steps.
struct SaEngine {
  // model, data and linear constraints
  const model::Groups groups;
  std::vector<pairs::GroupData> data;
  const bool constrained;
  const bool can_use_blocks;
  const Eigen::SparseMatrix<double> K_sparse;
  const Eigen::VectorXd C_offset;
  // sizes and settings
  const int df;
  const int batch_size;
  const int epoch_length;
  const double n_obs;
  const bool verbose;

  // pairs with residual covariances, block partitions and sampler
  std::vector<std::vector<int>> rescov_pairs;
  std::vector<workers::BlockPartition> group_partitions;
  PairSampler sampler;

  // current free parameters and their matrices
  Eigen::VectorXd x;
  std::vector<model::Matrices> current;

  // step counters
  int iter = 0;
  int rejections = 0;
  int skipped = 0;
  int halved_steps = 0;

  // recorded path
  std::vector<Eigen::VectorXd> path_vector;
  std::vector<double> path_nll;
  std::vector<int> path_iter;
  std::vector<int> path_phase;

  // Engine at START.
  // @param START Free starting values.
  // @param K Constraint map, empty without constraints.
  // @param C Constraint offset.
  // @param MODEL `lavaanpl_model` per group.
  // @param DATA Data list per group.
  // @param PAIRS_PER_ITERATION Pairs per step.
  // @param SEED Random seed.
  // @param VERBOSE Print the path.
  SaEngine(const Eigen::Ref<const Eigen::VectorXd> START, const Eigen::Ref<const Eigen::MatrixXd> K,
           const Eigen::Ref<const Eigen::VectorXd> C, const Rcpp::List &MODEL, const Rcpp::List &DATA,
           const int PAIRS_PER_ITERATION, const int SEED, const bool VERBOSE)
    : groups(MODEL, DATA),
      constrained(K.size() > 0),
      can_use_blocks(!constrained && std::all_of(groups.structure.begin(), groups.structure.end(),
                                                 [](const model::Structure &s) { return s.nimplied == 0; })),
      K_sparse(K.sparseView()),
      C_offset(C),
      df(START.size()),
      batch_size(std::min(PAIRS_PER_ITERATION, groups.npairs)),
      epoch_length((groups.npairs + batch_size - 1) / batch_size),
      n_obs(groups.n),
      verbose(VERBOSE),
      rescov_pairs(groups.ngroups),
      sampler(groups, SEED),
      x(START) {
    // group data, block partitions and residual-covariance pairs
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

  // Seconds since START_TIME.
  // @param START_TIME Start time.
  static double elapsed_seconds(const Clock::time_point START_TIME) {
    return std::chrono::duration<double>(Clock::now() - START_TIME).count();
  }

  // User vector from free parameters.
  // @param FREE_VEC Free parameters.
  Eigen::VectorXd expand(const Eigen::VectorXd &FREE_VEC) const {
    return constrained ? Eigen::VectorXd(K_sparse * FREE_VEC + C_offset) : FREE_VEC;
  }

  // User direction from a free direction.
  // @param FREE_DIR Free direction.
  Eigen::VectorXd expand_direction(const Eigen::VectorXd &FREE_DIR) const {
    return constrained ? Eigen::VectorXd(K_sparse * FREE_DIR) : FREE_DIR;
  }

  // Free vector from a user gradient or direction.
  // @param USER_VEC User vector.
  Eigen::VectorXd project_user(const Eigen::VectorXd &USER_VEC) const {
    return constrained ? Eigen::VectorXd(K_sparse.transpose() * USER_VEC) : USER_VEC;
  }

  // Free diagonal from a user diagonal, through K squared.
  // @param USER_DIAG User diagonal.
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

  // Whether a group needs the Fisher per case, mixed items or no tables.
  bool has_observation_fisher() const {
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Items &items = groups.structure[g].items;
      const bool has_mixed = items.nnum > 0 && items.nnum < items.p;
      const bool has_untabled_ordinal = !data[g].tables && items.nnum < items.p;
      if (has_mixed || has_untabled_ordinal) return true;
    }
    return false;
  }

  // CANDIDATE, or its first feasible blend with FALLBACK.
  // @param CANDIDATE Free parameters.
  // @param FALLBACK Feasible free parameters.
  Eigen::VectorXd ensure_feasible(const Eigen::VectorXd &CANDIDATE, const Eigen::VectorXd &FALLBACK) const {
    if (CANDIDATE.allFinite() && is_feasible(groups.matrices(expand(CANDIDATE)))) return CANDIDATE;
    double weight = 0.5;
    for (int attempt = 0; attempt < MAX_BACKTRACK_HALVINGS; attempt++) {
      const Eigen::VectorXd blended = weight * CANDIDATE + (1.0 - weight) * FALLBACK;
      if (blended.allFinite() && is_feasible(groups.matrices(expand(blended)))) return blended;
      weight *= 0.5;
    }
    return FALLBACK;
  }

  // Whether the matrices lie inside the parameter space.
  // @param PARS Matrices per group.
  bool is_feasible(const std::vector<model::Matrices> &PARS) const {
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Matrices &par = PARS[g];
      const model::Structure &S = groups.structure[g];
      // finite loadings, sd and scales within bounds
      if (!par.lambda_ib_inv.allFinite() || !par.sd.allFinite() ||
          !(par.sd.array() > MIN_POSITIVE_SCALE).all() || !(par.sd.array() < MAX_POSITIVE_SCALE).all()) return false;
      if (!S.standardised) {
        if (!par.scale.allFinite() || !(par.scale.array() > MIN_POSITIVE_SCALE).all() ||
            !(par.scale.array() < MAX_POSITIVE_SCALE).all() || !par.tau_std.allFinite()) return false;
      }
      // ordered thresholds
      for (int k = 0; k < S.p; k++) {
        const int tk = S.items.tau_offset(k);
        for (int c = 1; c < S.items.cat(k) - 1; c++) {
          if (par.tau(tk + c) <= par.tau(tk + c - 1)) return false;
        }
      }
      // positive definite latent covariance
      if (S.latcov == model::LatCov::direct && (!par.psi.allFinite() || par.psi.llt().info() != Eigen::Success))
        return false;
      const Eigen::VectorXd sc = S.standardised ? Eigen::VectorXd::Ones(S.p) : par.scale;
      const Eigen::VectorXd v = par.common_var.cwiseProduct(sc.cwiseAbs2());
      if (!v.allFinite()) return false;
      // implied correlation of pair r below one
      auto pair_corr_ok = [&](const int r) {
        const double rho = pairs::Pair(par, r, false).rho;
        return std::isfinite(rho) && std::abs(rho) < MAX_IMPLIED_CORR;
      };
      // pairs with residual covariance, then pairs whose variances reach one
      for (const int r : rescov_pairs[g]) {
        if (!pair_corr_ok(r)) return false;
      }
      if (v.maxCoeff() < 1.0) continue;
      for (int r = 0; r < S.items.npairs; r++) {
        if (v(S.items.pair_k[r]) * v(S.items.pair_l[r]) >= 1.0 && !pair_corr_ok(r)) return false;
      }
    }
    return true;
  }

  // Move to CANDIDATE when it is feasible.
  // @param CANDIDATE Free parameters.
  bool move_to(const Eigen::VectorXd &CANDIDATE) {
    if (!CANDIDATE.allFinite()) return false;
    std::vector<model::Matrices> pars = groups.matrices(expand(CANDIDATE));
    if (!is_feasible(pars)) return false;
    x = CANDIDATE;
    current = std::move(pars);
    return true;
  }

  // Negative pairwise log-likelihood per observation at the current point.
  double full_objective() const {
    double ll = 0.0;
    for (int g = 0; g < groups.ngroups; g++) {
      workers::PairLoglik worker(current[g], data[g], sampler.all_pairs[g], pairs::Order::value);
      reduce_pairs(worker, sampler.all_pairs[g].size());
      Eigen::VectorXd empty_grad;
      Eigen::MatrixXd empty_hess, empty_scores;
      pairs::add_univariate(current[g], data[g], pairs::Order::value, worker.ll, empty_grad, empty_hess, empty_scores);
      ll += worker.ll;
    }
    return std::isfinite(ll) ? -ll / n_obs : R_PosInf;
  }

  // Univariate weights of the items in the drawn pairs.
  // @param GROUP_INDEX Group.
  // @param SUBSET Drawn pairs of the group.
  // @param PAIR_SCALE Pair count over drawn pairs.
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

  // Free gradient per observation on the drawn pairs, scaled to all pairs.
  // @param PARS Matrices per group.
  // @param GRADIENT Output gradient.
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

  // Base gain from the Fisher on the drawn pairs.
  // @param PARS Matrices per group.
  // @param PRECOND Preconditioner to update.
  void refresh_base_fisher(const std::vector<model::Matrices> &PARS, LimitedMemoryPreconditioner &PRECOND) const {
    const std::vector<std::vector<int>> &SUBSET = *sampler.drawn;
    const double pair_scale = sampler.pair_scale;
    // diagonal base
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

    // block base, blocks in global positions
    std::vector<std::vector<int>> all_indices;
    std::vector<Eigen::MatrixXd> all_matrices;
    for (int g = 0; g < groups.ngroups; g++) {
      const workers::BlockPartition &part = group_partitions[g];
      workers::PairFisher worker(PARS[g], data[g], SUBSET[g], workers::FisherMode::block_diagonal, nullptr, &part);
      reduce_pairs(worker, SUBSET[g].size());
      for (auto &B : worker.block_out) B *= pair_scale;
      if (data[g].ufreq.size() > 0) {
        const Eigen::VectorXd item_w = item_weights_for_subset(g, SUBSET[g], pair_scale);
        pairs::add_univariate_fisher(PARS[g], data[g], nullptr, nullptr, nullptr, nullptr, item_w,
                                     &worker.block_out, &part.block_id, &part.local_pos);
      }
      const int offset = groups.parameter_offset[g];
      for (std::size_t b = 0; b < part.members.size(); b++) {
        std::vector<int> global_idx = part.members[b];
        for (int &idx : global_idx) idx += offset;
        all_indices.push_back(std::move(global_idx));
        all_matrices.push_back(worker.block_out[b] / n_obs);
      }
    }
    PRECOND.set_block_fisher(all_indices, all_matrices);
  }

  // Curvature pairs along the scale direction of each factor.
  // @param PARS Matrices per group.
  // @param PRECOND Preconditioner to update.
  void seed_factor_scale_pairs(const std::vector<model::Matrices> &PARS, LimitedMemoryPreconditioner &PRECOND) const {
    if (PRECOND.memory <= 0) return;
    const Eigen::VectorXd user_vec = expand(x);
    for (int g = 0; g < groups.ngroups; g++) {
      const model::Structure &S = groups.structure[g];
      const int offset = groups.parameter_offset[g];
      for (int v = 0; v < S.nvar; v++) {
        const int h = S.logsd_factor[v];
        Eigen::VectorXd user_dir = Eigen::VectorXd::Zero(groups.d);
        const int logsd_user = S.ext_to_user[S.first.logsd + v];
        if (logsd_user < 0) continue;
        // log sd up, its loadings down
        user_dir(offset + logsd_user) = 1.0;
        for (int k = 0; k < S.p; k++) {
          for (std::size_t a = 0; a < S.lambda_index[k].size(); a++) {
            if (S.lambda_factor[k][a] != h) continue;
            const int ext_idx = S.lambda_index[k][a];
            const int u_idx = S.ext_to_user[ext_idx];
            if (u_idx >= 0) user_dir(offset + u_idx) = -user_vec(offset + u_idx);
          }
        }
        // covariances, regressions and means follow the scale
        if (S.latcov == model::LatCov::direct) {
          for (int c = 0; c < S.ncorr; c++) {
            if (S.corr_row[c] != h && S.corr_col[c] != h) continue;
            const int ext_idx = S.first.corr + c;
            const int u_idx = S.ext_to_user[ext_idx];
            if (u_idx >= 0) user_dir(offset + u_idx) = user_vec(offset + u_idx);
          }
        }
        for (int b = 0; b < S.nreg; b++) {
          const int ext_idx = S.first.beta + b;
          const int u_idx = S.ext_to_user[ext_idx];
          if (u_idx < 0) continue;
          if (S.beta_row[b] == h) user_dir(offset + u_idx) += user_vec(offset + u_idx);
          if (S.beta_col[b] == h) user_dir(offset + u_idx) -= user_vec(offset + u_idx);
        }
        for (int a = 0; a < S.nmean; a++) {
          if (S.alpha_factor[a] != h) continue;
          const int ext_idx = S.first.alpha + a;
          const int u_idx = S.ext_to_user[ext_idx];
          if (u_idx >= 0) user_dir(offset + u_idx) = user_vec(offset + u_idx);
        }
        for (int a = 0; a < S.ngam; a++) {
          if (S.gamma_factor[a] != h) continue;
          const int u_idx = S.ext_to_user[S.first.gamma + a];
          if (u_idx >= 0) user_dir(offset + u_idx) = user_vec(offset + u_idx);
        }
        // pair of the free direction and its Fisher product
        const Eigen::VectorXd free_dir = project_user(user_dir);
        if (free_dir.squaredNorm() <= 1e-24) continue;
        const Eigen::VectorXd fisher_dir = fisher_vector_product(PARS, free_dir);
        PRECOND.push(free_dir, fisher_dir);
      }
    }
  }

  // Fisher on the drawn pairs times a free direction, per observation.
  // @param PARS Matrices per group.
  // @param FREE_DIR Free direction.
  Eigen::VectorXd fisher_vector_product(const std::vector<model::Matrices> &PARS,
                                        const Eigen::VectorXd &FREE_DIR) const {
    const std::vector<std::vector<int>> &SUBSET = *sampler.drawn;
    const double pair_scale = sampler.pair_scale;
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

  // Damped inverse of the Fisher information over all pairs.
  // @param PARS Matrices per group.
  // @param DAMPING Starting damping.
  // @param INV_FISHER Output inverse.
  bool full_fisher_inverse(const std::vector<model::Matrices> &PARS, const double DAMPING,
                           Eigen::MatrixXd &INV_FISHER) const {
    // user Fisher per group, then the free one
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
    fisher = 0.5 * (fisher + fisher.transpose());

    // damp the diagonal until Cholesky works
    const Eigen::VectorXd diag_scale = fisher.diagonal().cwiseAbs().cwiseMax(1e-8);
    double damp = std::max(DAMPING, 1e-10);
    for (int attempt = 0; attempt < 6; attempt++) {
      Eigen::MatrixXd damped = fisher;
      damped.diagonal() += damp * diag_scale;
      Eigen::LLT<Eigen::MatrixXd> llt(damped);
      if (llt.info() == Eigen::Success) {
        INV_FISHER = llt.solve(Eigen::MatrixXd::Identity(df, df));
        if (INV_FISHER.allFinite()) {
          INV_FISHER = 0.5 * (INV_FISHER + INV_FISHER.transpose());
          return true;
        }
      }
      damp *= 10.0;
    }
    return false;
  }

  // Record a point of the path, printed when verbose.
  // @param FREE_VEC Free parameters.
  // @param NLL Objective, NA when not computed.
  // @param PHASE Phase.
  void record_path(const Eigen::VectorXd &FREE_VEC, const double NLL, const SaPhase PHASE) {
    path_vector.push_back(expand(FREE_VEC));
    path_nll.push_back(NLL);
    path_iter.push_back(iter);
    path_phase.push_back(static_cast<int>(PHASE));
    if (verbose) {
      Rcpp::Rcout << "Phase " << static_cast<int>(PHASE) << " | iteration " << iter;
      if (std::isfinite(NLL)) Rcpp::Rcout << " | objective " << NLL;
      Rcpp::Rcout << "\n";
    }
  }

  // One SA step on fresh pairs, halved until feasible.
  // @param PRECOND Gain.
  // @param STEP_SIZE Step size.
  void take_step(const LimitedMemoryPreconditioner &PRECOND, const double STEP_SIZE) {
    iter++;
    sampler.draw_subset(batch_size);
    Eigen::VectorXd grad;
    if (!stochastic_gradient(current, grad)) {
      skipped++;
      return;
    }
    Eigen::VectorXd step = STEP_SIZE * PRECOND.apply(grad);
    if (!step.allFinite()) {
      skipped++;
      return;
    }
    for (int attempt = 0; attempt < MAX_BACKTRACK_HALVINGS; attempt++) {
      if (move_to(x - step)) {
        if (attempt > 0) halved_steps++;
        return;
      }
      step *= 0.5;
      rejections++;
    }
    skipped++;
  }
};

}  // namespace

// Pairwise stochastic approximation. Burn-in, an optional QN starting
// inverse, then Polyak-Ruppert averaging.
// @param START Free starting values.
// @param K Constraint map, empty without constraints.
// @param C Constraint offset.
// @param MODEL `lavaanpl_model` per group.
// @param DATA Data list per group.
// @param PAIRS_PER_ITERATION Pairs per step.
// @param ALPHA Step size per epoch.
// @param BURN_EPOCHS Burn-in epochs, negative for the default.
// @param SQN_MEMORY Curvature pairs kept.
// @param AVERAGE_EPOCHS Averaged epochs, negative for the default.
// @param DECAY Step decay exponent.
// @param COMPUTE_FISHER_INVERSE Try the full Fisher inverse.
// @param QN_INVERSE Return a QN starting inverse.
// @param FISHER_DAMPING Damping of the Fisher.
// @param SEED Random seed.
// @param VERBOSE Print the path.
// [[Rcpp::export]]
Rcpp::List cpp_sa(
    const Eigen::Map<Eigen::VectorXd> START,
    const Eigen::Map<Eigen::MatrixXd> K,
    const Eigen::Map<Eigen::VectorXd> C,
    const Rcpp::List MODEL,
    const Rcpp::List DATA,
    const int PAIRS_PER_ITERATION,
    const double ALPHA,
    const int BURN_EPOCHS,
    const int SQN_MEMORY,
    const int AVERAGE_EPOCHS,
    const double DECAY,
    const bool COMPUTE_FISHER_INVERSE,
    const bool QN_INVERSE,
    const double FISHER_DAMPING,
    const int SEED,
    const bool VERBOSE = false
) {
  // start
  SaEngine engine(START, K, C, MODEL, DATA, PAIRS_PER_ITERATION, SEED, VERBOSE);
  if (!engine.move_to(START)) Rcpp::stop("The starting values are outside the parameter space.");
  const int burn_epochs = BURN_EPOCHS >= 0 ? BURN_EPOCHS : (QN_INVERSE ? 10 : 16);
  const int average_epochs = AVERAGE_EPOCHS >= 0
    ? AVERAGE_EPOCHS
    : std::max(30, static_cast<int>(std::ceil(800.0 / engine.epoch_length)));
  const double start_nll = engine.full_objective();
  if (!std::isfinite(start_nll)) Rcpp::stop("The starting values are outside the parameter space.");
  engine.record_path(engine.x, start_nll, SaPhase::start);

  // gain and batch sizes of the base Fisher and the curvature pairs
  LimitedMemoryPreconditioner precond(SQN_MEMORY, engine.df);
  const bool obs_fisher = engine.has_observation_fisher();
  const int base_fisher_batch = engine.groups.npairs <= 2000 ? engine.groups.npairs : std::min(engine.groups.npairs, 512);
  const int sqn_batch = obs_fisher
    ? std::min(engine.groups.npairs, std::max(engine.batch_size * 4, 32))
    : base_fisher_batch;

  // burn-in, base gain and scale pairs first
  const Clock::time_point burn_start = Clock::now();
  engine.sampler.draw_subset(base_fisher_batch);
  engine.refresh_base_fisher(engine.current, precond);
  engine.seed_factor_scale_pairs(engine.current, precond);

  const double burn_step = ALPHA / static_cast<double>(engine.epoch_length);
  Eigen::VectorXd prev_epoch_mean = engine.x;

  for (int e = 0; e < burn_epochs; e++) {
    // epoch of steps and its mean
    Eigen::VectorXd epoch_mean = Eigen::VectorXd::Zero(engine.df);
    for (int i = 0; i < engine.epoch_length; i++) {
      engine.take_step(precond, burn_step);
      epoch_mean += (engine.x - epoch_mean) / static_cast<double>(i + 1);
      Rcpp::checkUserInterrupt();
    }

    // one curvature pair per epoch, from the epoch means
    if (SQN_MEMORY > 0) {
      const Eigen::VectorXd epoch_delta = epoch_mean - prev_epoch_mean;
      if (epoch_delta.squaredNorm() > 1e-24) {
        const std::vector<model::Matrices> mean_pars = engine.groups.matrices(engine.expand(epoch_mean));
        const std::vector<model::Matrices> &eval_pars = engine.is_feasible(mean_pars) ? mean_pars : engine.current;
        engine.sampler.draw_subset(sqn_batch);
        const Eigen::VectorXd fisher_delta = engine.fisher_vector_product(eval_pars, epoch_delta);
        precond.push(epoch_delta, fisher_delta);
      }
    }
    prev_epoch_mean = epoch_mean;
    engine.record_path(epoch_mean, NA_REAL, SaPhase::burn_in);

    // base gain refreshed halfway
    if (e + 1 == burn_epochs / 2 && burn_epochs >= 4) {
      engine.sampler.draw_subset(base_fisher_batch);
      engine.refresh_base_fisher(engine.current, precond);
      precond.pairs.clear();
      engine.seed_factor_scale_pairs(engine.current, precond);
    }
  }
  engine.move_to(prev_epoch_mean);
  const Eigen::VectorXd x_burn = engine.x;
  const double t_burn = SaEngine::elapsed_seconds(burn_start);

  // QN starting inverse, full Fisher or the burn-in gain
  Eigen::MatrixXd inv_fisher;
  bool fisher_computed = false;
  double t_fisher = 0.0;
  if (QN_INVERSE) {
    const Clock::time_point fisher_start = Clock::now();
    if (COMPUTE_FISHER_INVERSE) {
      fisher_computed = engine.full_fisher_inverse(engine.current, FISHER_DAMPING, inv_fisher);
    }
    if (!fisher_computed) {
      inv_fisher.resize(engine.df, engine.df);
      for (int j = 0; j < engine.df; j++) {
        inv_fisher.col(j) = precond.apply(Eigen::VectorXd::Unit(engine.df, j));
      }
      inv_fisher = (0.5 * (inv_fisher + inv_fisher.transpose())).eval();
      if (!inv_fisher.allFinite() || Eigen::LLT<Eigen::MatrixXd>(inv_fisher).info() != Eigen::Success) {
        inv_fisher.resize(0, 0);
      }
    }
    t_fisher = SaEngine::elapsed_seconds(fisher_start);
  }

  // averaging with decaying steps
  const int skipped_before_avg = engine.skipped;
  const int rejections_before_avg = engine.rejections;
  const int halved_before_avg = engine.halved_steps;

  const int total_avg_iters = average_epochs * engine.epoch_length;
  Eigen::VectorXd avg = engine.x;

  const Clock::time_point avg_start = Clock::now();
  if (total_avg_iters > 0) {
    for (int s = 1; s <= total_avg_iters; s++) {
      const double step_size = burn_step * std::pow(1.0 + static_cast<double>(s) / engine.epoch_length, -DECAY);
      engine.take_step(precond, step_size);
      avg += (engine.x - avg) / static_cast<double>(s);
      if (s % engine.epoch_length == 0) {
        engine.record_path(avg, NA_REAL, SaPhase::averaging);
        Rcpp::checkUserInterrupt();
      }
    }
    avg = engine.ensure_feasible(avg, engine.x);
  }
  const double t_avg = SaEngine::elapsed_seconds(avg_start);

  // output
  const std::string gain_name = fisher_computed
    ? "fisher"
    : (precond.pairs.empty() ? (precond.use_blocks ? "block_fisher" : "diagonal_fisher") : "sqn");

  return Rcpp::List::create(
    Rcpp::Named("parameter_vector") = engine.expand(avg),
    Rcpp::Named("last_iterate") = engine.expand(engine.x),
    Rcpp::Named("burn_in_iterate") = engine.expand(x_burn),
    Rcpp::Named("epoch_length") = engine.epoch_length,
    Rcpp::Named("pairs_per_iteration") = engine.batch_size,
    Rcpp::Named("burn_epochs") = burn_epochs,
    Rcpp::Named("sqn_pairs") = static_cast<int>(precond.pairs.size()),
    Rcpp::Named("average_epochs") = average_epochs,
    Rcpp::Named("iterations") = engine.iter,
    Rcpp::Named("averaged") = total_avg_iters,
    Rcpp::Named("gain") = gain_name,
    Rcpp::Named("fisher_computed") = fisher_computed,
    Rcpp::Named("invh") = inv_fisher,
    Rcpp::Named("rejections") = engine.rejections,
    Rcpp::Named("rejections_averaging") = engine.rejections - rejections_before_avg,
    Rcpp::Named("skipped_averaging") = engine.skipped - skipped_before_avg,
    Rcpp::Named("halved_averaging") = engine.halved_steps - halved_before_avg,
    Rcpp::Named("path") = Rcpp::List::create(
      Rcpp::Named("iter") = engine.path_iter,
      Rcpp::Named("phase") = engine.path_phase,
      Rcpp::Named("parameter_vector") = engine.path_vector,
      Rcpp::Named("nll") = engine.path_nll
    ),
    Rcpp::Named("time") = Rcpp::NumericVector::create(
      Rcpp::Named("burn_in") = t_burn,
      Rcpp::Named("fisher") = t_fisher,
      Rcpp::Named("averaging") = t_avg
    )
  );
}
