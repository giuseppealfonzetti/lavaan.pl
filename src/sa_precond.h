#ifndef SA_PRECOND_H
#define SA_PRECOND_H

#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>
#include <utility>
#include <vector>

#include <RcppEigen.h>

namespace sa {

// curvature guard and block inversion constants
constexpr double CURVATURE_RATIO_LIMIT = 1e4;
constexpr double DEFAULT_CURVATURE_FLOOR = 1e-6;
constexpr double BLOCK_FISHER_DAMPING = 1e-4;
constexpr int MAX_PROJECTED_BLOCK_SIZE = 60;

// Symmetrise and invert a damped positive-definite matrix in place.
// @param MAT Matrix to symmetrise, floor, damp, and overwrite on success.
// @param INV Output symmetrised inverse matrix.
// @param INIT_DAMP Initial relative diagonal damping.
inline bool invert_damped_spd(Eigen::MatrixXd &MAT, Eigen::MatrixXd &INV, const double INIT_DAMP) {
  const int sz = static_cast<int>(MAT.rows());
  MAT = 0.5 * (MAT + MAT.transpose());
  for (int i = 0; i < sz; i++) {
    if (MAT(i, i) <= 0.0) {
      MAT.row(i).setZero();
      MAT.col(i).setZero();
      MAT(i, i) = 1.0;
    }
  }
  const Eigen::VectorXd diag_ref = MAT.diagonal().cwiseMax(DEFAULT_CURVATURE_FLOOR);
  double damp = INIT_DAMP;
  for (int attempt = 0; attempt < 6; attempt++) {
    Eigen::MatrixXd damped = MAT;
    damped.diagonal() = diag_ref + damp * diag_ref;
    Eigen::LLT<Eigen::MatrixXd> llt(damped);
    if (llt.info() == Eigen::Success) {
      INV = llt.solve(Eigen::MatrixXd::Identity(sz, sz));
      if (INV.allFinite()) {
        MAT = std::move(damped);
        INV = 0.5 * (INV + INV.transpose());
        return true;
      }
    }
    damp *= 10.0;
  }
  return false;
}

// Curvature pair (s, y) with reciprocal inner product 1 / (s' y).
struct CurvaturePair {
  Eigen::VectorXd step;
  Eigen::VectorXd curvature_step;
  double inv_dot = 0.0;
};

// One inverted Fisher block of the base gain matrix.
struct PreconditionerBlock {
  std::vector<int> indices;
  Eigen::MatrixXd curvature;
  Eigen::MatrixXd inverse;
};

// Limited-memory SQN gain with pinned scale pairs and FIFO Byrd pairs.
struct SqnPreconditioner {
  // configuration and state flags
  int memory = 10;
  int dim = 0;
  bool frozen = false;
  bool use_blocks = false;

  // diagonal or block-diagonal base Fisher and inverse
  Eigen::VectorXd base_diag;
  Eigen::VectorXd base_curv;
  std::vector<PreconditionerBlock> blocks;

  // pinned factor-scale pairs and FIFO Byrd pairs
  std::vector<CurvaturePair> pinned_pairs;
  std::deque<CurvaturePair> pairs;

  // curvature pair counters
  int n_accepted = 0;
  int n_skipped = 0;

  // Build an SQN preconditioner with unit diagonal base.
  // @param MEMORY Maximum number of Byrd pairs.
  // @param DIM Free parameter dimension.
  SqnPreconditioner(const int MEMORY, const int DIM)
    : memory(std::max(0, MEMORY)),
      dim(DIM),
      base_diag(Eigen::VectorXd::Ones(DIM)),
      base_curv(Eigen::VectorXd::Ones(DIM)) {}

  // Freeze the gain matrix so later updates become no-ops.
  void freeze() { frozen = true; }

  // Clear pinned factor-scale pairs.
  void clear_pinned_pairs() {
    if (frozen) return;
    pinned_pairs.clear();
  }

  // Total number of active curvature pairs.
  int total_pairs() const {
    return static_cast<int>(pinned_pairs.size() + pairs.size());
  }

  // Set a floored diagonal base Fisher and inverse.
  // @param DIAG_FISHER Diagonal of the base expected Fisher.
  void set_diagonal_fisher(const Eigen::VectorXd &DIAG_FISHER) {
    if (frozen) return;
    pairs.clear();
    use_blocks = false;
    blocks.clear();
    if (dim <= 0) return;
    const double max_curv = DIAG_FISHER.size() > 0 && DIAG_FISHER.allFinite() ? DIAG_FISHER.maxCoeff() : 0.0;
    if (max_curv <= 0.0) {
      base_curv.setOnes(dim);
      base_diag.setOnes(dim);
      return;
    }
    base_curv = (DIAG_FISHER.array() > 0.0).select(DIAG_FISHER.cwiseMax(DEFAULT_CURVATURE_FLOOR), 1.0);
    base_diag = base_curv.cwiseInverse();
  }

  // Invert damped block-diagonal Fisher matrices for the base gain.
  // @param BLOCK_INDICES Free-space indices for each block.
  // @param BLOCK_MATRICES Symmetric Fisher blocks.
  void set_block_fisher(const std::vector<std::vector<int>> &BLOCK_INDICES,
                        const std::vector<Eigen::MatrixXd> &BLOCK_MATRICES) {
    if (frozen) return;
    pairs.clear();
    if (dim <= 0) return;
    double max_diag = 0.0;
    for (const auto &M : BLOCK_MATRICES) {
      if (M.size() > 0 && M.allFinite()) max_diag = std::max(max_diag, M.diagonal().maxCoeff());
    }
    if (max_diag <= 0.0) {
      set_diagonal_fisher(Eigen::VectorXd::Zero(dim));
      return;
    }
    use_blocks = true;
    blocks.clear();
    blocks.reserve(BLOCK_INDICES.size());

    for (std::size_t b = 0; b < BLOCK_INDICES.size(); b++) {
      const int sz = static_cast<int>(BLOCK_INDICES[b].size());
      if (!BLOCK_MATRICES[b].allFinite()) {
        blocks.push_back(PreconditionerBlock{
          BLOCK_INDICES[b],
          Eigen::MatrixXd::Identity(sz, sz),
          Eigen::MatrixXd::Identity(sz, sz)
        });
        continue;
      }
      Eigen::MatrixXd B = BLOCK_MATRICES[b];
      Eigen::MatrixXd inv_B;
      if (!invert_damped_spd(B, inv_B, BLOCK_FISHER_DAMPING)) {
        const Eigen::VectorXd diag_ref = B.diagonal().cwiseMax(DEFAULT_CURVATURE_FLOOR);
        B = diag_ref.asDiagonal();
        inv_B = diag_ref.cwiseInverse().asDiagonal();
      }
      blocks.push_back(PreconditionerBlock{BLOCK_INDICES[b], std::move(B), std::move(inv_B)});
    }
  }

  // Project user-space block Fisher through K into connected free blocks.
  // @param USER_BLOCK_INDICES User-space indices per block.
  // @param USER_BLOCK_MATRICES User-space Fisher blocks.
  // @param K_SPARSE Linear constraint matrix.
  void set_projected_block_fisher(const std::vector<std::vector<int>> &USER_BLOCK_INDICES,
                                  const std::vector<Eigen::MatrixXd> &USER_BLOCK_MATRICES,
                                  const Eigen::SparseMatrix<double> &K_SPARSE) {
    if (frozen) return;
    if (K_SPARSE.size() == 0) {
      set_block_fisher(USER_BLOCK_INDICES, USER_BLOCK_MATRICES);
      return;
    }

    const int d_free = static_cast<int>(K_SPARSE.cols());
    const Eigen::SparseMatrix<double, Eigen::RowMajor> K_row(K_SPARSE);

    // union-find over free coordinates coupled by any user block
    std::vector<int> parent(d_free);
    std::iota(parent.begin(), parent.end(), 0);
    // path-compressed root lookup
    auto find_root = [&](int x) {
      while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };
    // merge two components
    auto unite = [&](int a, int b) {
      a = find_root(a);
      b = find_root(b);
      if (a != b) parent[b] = a;
    };

    const std::size_t n_ublk = USER_BLOCK_INDICES.size();
    std::vector<std::vector<int>> ublk_free_cols(n_ublk);
    for (std::size_t b = 0; b < n_ublk; b++) {
      auto &cols = ublk_free_cols[b];
      for (const int u : USER_BLOCK_INDICES[b]) {
        for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(K_row, u); it; ++it) {
          cols.push_back(static_cast<int>(it.col()));
        }
      }
      if (cols.empty()) continue;
      std::sort(cols.begin(), cols.end());
      cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
      for (std::size_t i = 1; i < cols.size(); i++) unite(cols[0], cols[i]);
    }

    // assign each free coordinate to its connected component
    std::vector<int> comp_id(d_free, -1);
    std::vector<int> comp_pos(d_free, -1);
    std::vector<int> root_to_comp(d_free, -1);
    std::vector<std::vector<int>> comp_members;
    for (int f = 0; f < d_free; f++) {
      const int r = find_root(f);
      if (root_to_comp[r] < 0) {
        root_to_comp[r] = static_cast<int>(comp_members.size());
        comp_members.emplace_back();
      }
      const int cid = root_to_comp[r];
      comp_id[f] = cid;
      comp_pos[f] = static_cast<int>(comp_members[cid].size());
      comp_members[cid].push_back(f);
    }

    // allocate dense matrices for bounded components, diagonal for large ones
    const std::size_t n_comp = comp_members.size();
    std::vector<Eigen::MatrixXd> comp_mat(n_comp);
    Eigen::VectorXd oversized_diag = Eigen::VectorXd::Zero(d_free);
    for (std::size_t c = 0; c < n_comp; c++) {
      const int sz = static_cast<int>(comp_members[c].size());
      if (sz <= MAX_PROJECTED_BLOCK_SIZE) comp_mat[c] = Eigen::MatrixXd::Zero(sz, sz);
    }

    // accumulate K' F_b K into each component
    for (std::size_t b = 0; b < n_ublk; b++) {
      const auto &cols = ublk_free_cols[b];
      if (cols.empty()) continue;
      const int cid = comp_id[cols[0]];
      const auto &u_idx = USER_BLOCK_INDICES[b];
      const int m = static_cast<int>(u_idx.size());
      const int k = static_cast<int>(cols.size());
      Eigen::MatrixXd Kb = Eigen::MatrixXd::Zero(m, k);
      for (int i = 0; i < m; i++) {
        for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(K_row, u_idx[i]); it; ++it) {
          const int col = static_cast<int>(it.col());
          const int pos = static_cast<int>(std::lower_bound(cols.begin(), cols.end(), col) - cols.begin());
          Kb(i, pos) += it.value();
        }
      }
      const Eigen::MatrixXd FK = USER_BLOCK_MATRICES[b] * Kb;
      if (comp_mat[cid].size() > 0) {
        const Eigen::MatrixXd proj = Kb.transpose() * FK;
        Eigen::MatrixXd &M = comp_mat[cid];
        for (int j = 0; j < k; j++) {
          const int pj = comp_pos[cols[j]];
          for (int i = 0; i < k; i++) M(comp_pos[cols[i]], pj) += proj(i, j);
        }
      } else {
        for (int j = 0; j < k; j++) oversized_diag(cols[j]) += Kb.col(j).dot(FK.col(j));
      }
    }

    // collect final free blocks and invert
    std::vector<std::vector<int>> free_indices;
    std::vector<Eigen::MatrixXd> free_matrices;
    free_indices.reserve(n_comp);
    free_matrices.reserve(n_comp);
    for (std::size_t c = 0; c < n_comp; c++) {
      if (comp_mat[c].size() > 0) {
        free_indices.push_back(std::move(comp_members[c]));
        free_matrices.push_back(std::move(comp_mat[c]));
      } else {
        for (const int f : comp_members[c]) {
          free_indices.push_back({f});
          Eigen::MatrixXd M1(1, 1);
          M1(0, 0) = oversized_diag(f);
          free_matrices.push_back(std::move(M1));
        }
      }
    }
    set_block_fisher(free_indices, free_matrices);
  }

  // Apply the base inverse gain or base curvature to V.
  // @param V Input vector.
  // @param CURV True to multiply by base curvature instead of its inverse.
  Eigen::VectorXd apply_base(const Eigen::VectorXd &V, const bool CURV = false) const {
    if (!use_blocks) return (CURV ? base_curv : base_diag).cwiseProduct(V);
    Eigen::VectorXd out = Eigen::VectorXd::Zero(dim);
    using StackVec = Eigen::Matrix<double, Eigen::Dynamic, 1, 0, MAX_PROJECTED_BLOCK_SIZE, 1>;
    StackVec sub;
    StackVec prod;
    for (const auto &blk : blocks) {
      const Eigen::MatrixXd &M = CURV ? blk.curvature : blk.inverse;
      const int sz = static_cast<int>(blk.indices.size());
      if (sz == 1) {
        const int idx = blk.indices[0];
        out(idx) = M(0, 0) * V(idx);
      } else if (sz <= MAX_PROJECTED_BLOCK_SIZE) {
        sub.resize(sz);
        for (int i = 0; i < sz; i++) sub(i) = V(blk.indices[i]);
        prod.noalias() = M * sub;
        for (int i = 0; i < sz; i++) out(blk.indices[i]) = prod(i);
      } else {
        Eigen::VectorXd dsub(sz);
        for (int i = 0; i < sz; i++) dsub(i) = V(blk.indices[i]);
        const Eigen::VectorXd dprod = M * dsub;
        for (int i = 0; i < sz; i++) out(blk.indices[i]) = dprod(i);
      }
    }
    return out;
  }

  // Diagonal of the base inverse gain matrix.
  Eigen::VectorXd base_diagonal() const {
    if (!use_blocks) return base_diag;
    Eigen::VectorXd out = Eigen::VectorXd::Ones(dim);
    for (const auto &blk : blocks) {
      const int sz = static_cast<int>(blk.indices.size());
      for (int i = 0; i < sz; i++) out(blk.indices[i]) = blk.inverse(i, i);
    }
    return out;
  }

  // Access pinned pairs followed by FIFO Byrd pairs by flat index.
  // @param IDX Zero-based pair index.
  const CurvaturePair &pair_at(const int IDX) const {
    const int p = static_cast<int>(pinned_pairs.size());
    return IDX < p ? pinned_pairs[IDX] : pairs[IDX - p];
  }

  // Store a curvature pair if both Byrd stability checks pass.
  // @param STEP Displacement vector.
  // @param FISHER_STEP Fisher-vector product.
  // @param PINNED True to store in the non-evictable pinned layer.
  bool push(const Eigen::VectorXd &STEP, const Eigen::VectorXd &FISHER_STEP, const bool PINNED = false) {
    if (frozen || memory <= 0) return false;
    // record a skipped Byrd pair and fail
    auto reject = [&]() {
      if (!PINNED) n_skipped++;
      return false;
    };
    if (!STEP.allFinite() || !FISHER_STEP.allFinite()) return reject();
    if (STEP.squaredNorm() <= 1e-24) return reject();

    const double s_b_s = STEP.dot(apply_base(STEP, true));
    if (!std::isfinite(s_b_s) || s_b_s <= 1e-24) return reject();

    const double sy = STEP.dot(FISHER_STEP);
    if (!std::isfinite(sy) || sy < s_b_s / CURVATURE_RATIO_LIMIT) return reject();

    const double y_h_y = FISHER_STEP.dot(apply_base(FISHER_STEP, false));
    if (!std::isfinite(y_h_y) || y_h_y > CURVATURE_RATIO_LIMIT * sy) return reject();

    CurvaturePair pair{STEP, FISHER_STEP, 1.0 / sy};
    if (PINNED) {
      pinned_pairs.push_back(std::move(pair));
    } else {
      if (static_cast<int>(pairs.size()) >= memory) pairs.pop_front();
      pairs.push_back(std::move(pair));
      n_accepted++;
    }
    return true;
  }

  // Apply the two-loop L-BFGS gain over pinned and Byrd pairs.
  // @param GRADIENT Input gradient vector.
  Eigen::VectorXd apply(const Eigen::VectorXd &GRADIENT) const {
    const int k = total_pairs();
    if (k == 0) return apply_base(GRADIENT);

    Eigen::VectorXd q = GRADIENT;
    std::vector<double> alpha(k);
    for (int i = k - 1; i >= 0; i--) {
      const CurvaturePair &pr = pair_at(i);
      alpha[i] = pr.inv_dot * pr.step.dot(q);
      q.noalias() -= alpha[i] * pr.curvature_step;
    }
    Eigen::VectorXd r = apply_base(q);
    for (int i = 0; i < k; i++) {
      const CurvaturePair &pr = pair_at(i);
      const double beta = pr.inv_dot * pr.curvature_step.dot(r);
      r.noalias() += (alpha[i] - beta) * pr.step;
    }
    return r;
  }

  // Exact diagonal of the L-BFGS gain via the compact representation.
  Eigen::VectorXd diagonal() const {
    const Eigen::VectorXd base_d = base_diagonal().cwiseMax(1e-12);
    const int k = total_pairs();
    if (k == 0) return base_d;

    // scale columns by sqrt(inv_dot) so diag(R) = 1
    Eigen::MatrixXd S(dim, k);
    Eigen::MatrixXd Y(dim, k);
    Eigen::MatrixXd W(dim, k);
    for (int i = 0; i < k; i++) {
      const CurvaturePair &pr = pair_at(i);
      const double sc = std::sqrt(pr.inv_dot);
      S.col(i) = sc * pr.step;
      Y.col(i) = sc * pr.curvature_step;
      W.col(i) = apply_base(Y.col(i), false);
    }

    Eigen::MatrixXd R = Eigen::MatrixXd::Identity(k, k);
    for (int i = 0; i < k; i++) {
      for (int j = i + 1; j < k; j++) {
        R(i, j) = S.col(i).dot(Y.col(j));
      }
    }

    const Eigen::MatrixXd R_inv = R.triangularView<Eigen::Upper>().solve(Eigen::MatrixXd::Identity(k, k));
    if (!R_inv.allFinite()) return base_d;

    const Eigen::MatrixXd M_mid = Eigen::MatrixXd::Identity(k, k) + Y.transpose() * W;
    const Eigen::MatrixXd U = S * R_inv.transpose();
    const Eigen::MatrixXd UM = U * M_mid;
    Eigen::VectorXd diag = base_d;
    diag.array() += (UM.array() * U.array()).rowwise().sum() - 2.0 * (U.array() * W.array()).rowwise().sum();
    if (!diag.allFinite()) return base_d;
    return diag.cwiseMax(1e-12);
  }

  // Materialise the dense symmetrised gain matrix.
  Eigen::MatrixXd to_dense() const {
    Eigen::MatrixXd out(dim, dim);
    for (int j = 0; j < dim; j++) out.col(j) = apply(Eigen::VectorXd::Unit(dim, j));
    return 0.5 * (out + out.transpose());
  }
};

}  // namespace sa

#endif
