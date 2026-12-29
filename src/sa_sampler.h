#ifndef SA_SAMPLER_H
#define SA_SAMPLER_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#include "model.h"

namespace sa {

// Uniform without-replacement pair sampler across groups.
struct PairSampler {
  // group layout, RNG state and reusable buffers
  const model::Groups &groups;
  std::mt19937 rng;
  std::vector<int> pool;
  std::vector<std::vector<int>> all_pairs;
  std::vector<std::vector<int>> subset;
  // active draw pointer and inverse inclusion weight
  const std::vector<std::vector<int>> *drawn = nullptr;
  int drawn_size = 0;
  double pair_scale = 1.0;

  // Build a pair sampler seeded for reproducible draws.
  // @param GROUPS Group structures.
  // @param SEED RNG seed.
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

  // Draw COUNT pairs without replacement and update drawn and pair_scale.
  // @param COUNT Number of pairs to draw.
  void draw_subset(const int COUNT) {
    const int size = std::min(std::max(1, COUNT), groups.npairs);
    drawn_size = size;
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

// Smallest number of pairs directly informing any free parameter.
// @param GROUPS Group structures.
// @param K_SPARSE Optional linear constraint map.
inline int compute_min_support(const model::Groups &GROUPS,
                               const Eigen::SparseMatrix<double> *K_SPARSE = nullptr) {
  std::vector<bool> user_free(GROUPS.d, true);
  if (K_SPARSE && K_SPARSE->size() > 0) {
    user_free.assign(GROUPS.d, false);
    for (int col = 0; col < K_SPARSE->cols(); col++) {
      for (Eigen::SparseMatrix<double>::InnerIterator it(*K_SPARSE, col); it; ++it) {
        if (it.value() != 0.0 && it.row() >= 0 && it.row() < GROUPS.d) user_free[it.row()] = true;
      }
    }
  }

  int global_m = std::numeric_limits<int>::max();
  for (int g = 0; g < GROUPS.ngroups; g++) {
    const model::Structure &S = GROUPS.structure[g];
    const int offset = GROUPS.parameter_offset[g];
    const int npairs = S.items.npairs;

    auto ext_is_free = [&](const int ext_idx) {
      const int u_idx = S.ext_to_user[ext_idx];
      return u_idx >= 0 && user_free[offset + u_idx];
    };

    // any free residual covariance depends on a single pair
    if (S.has_rescov) {
      for (int r = 0; r < npairs; r++) {
        const int idx = S.rescov_index(S.items.pair_k[r], S.items.pair_l[r]);
        if (idx >= 0 && ext_is_free(idx)) return 1;
      }
    }

    // free item-level parameters enter p - 1 pairs
    if (S.p >= 2) {
      bool has_free_item_par = false;
      for (int t = 0; t < S.nthr && !has_free_item_par; t++) {
        if (ext_is_free(t)) has_free_item_par = true;
      }
      for (int k = 0; k < S.p && !has_free_item_par; k++) {
        if (S.nu_index[k] >= 0 && ext_is_free(S.nu_index[k])) has_free_item_par = true;
        if (S.scale_index[k] >= 0 && ext_is_free(S.scale_index[k])) has_free_item_par = true;
        for (const int idx : S.kappa_index[k]) {
          if (ext_is_free(idx)) {
            has_free_item_par = true;
            break;
          }
        }
      }
      if (has_free_item_par) global_m = std::min(global_m, S.p - 1);
    }

    // collect factor indicator sets from free and fixed nonzero loadings
    std::vector<std::vector<int>> factor_items(S.q);
    std::vector<bool> factor_has_free_loading(S.q, false);
    for (int k = 0; k < S.p; k++) {
      for (int h = 0; h < S.q; h++) {
        const double val = S.lambda(k, h);
        if (std::isnan(val) || val != 0.0) factor_items[h].push_back(k);
      }
      for (std::size_t a = 0; a < S.lambda_index[k].size(); a++) {
        if (ext_is_free(S.lambda_index[k][a])) factor_has_free_loading[S.lambda_factor[k][a]] = true;
      }
    }

    // update min_support from free loadings and latent variances
    for (int h = 0; h < S.q; h++) {
      const int sz = static_cast<int>(factor_items[h].size());
      if (factor_has_free_loading[h]) {
        if (sz >= 2) {
          global_m = std::min(global_m, sz - 1);
        } else if (sz == 1 && S.p >= 2) {
          global_m = std::min(global_m, S.p - 1);
        }
      }
    }
    for (int v = 0; v < S.nvar; v++) {
      if (!ext_is_free(S.first.logsd + v)) continue;
      const int sz = static_cast<int>(factor_items[S.logsd_factor[v]].size());
      if (sz >= 2) global_m = std::min(global_m, sz * (sz - 1) / 2);
    }

    // distinct unordered item pairs linking two factors
    auto count_cross_pairs = [&](const int h1, const int h2) {
      int shared = 0;
      for (const int k : factor_items[h1]) {
        if (std::binary_search(factor_items[h2].begin(), factor_items[h2].end(), k)) shared++;
      }
      const int a = static_cast<int>(factor_items[h1].size());
      const int b = static_cast<int>(factor_items[h2].size());
      return a * b - shared * (shared + 1) / 2;
    };

    // update min_support from free regressions and latent correlations
    for (int b = 0; b < S.nreg; b++) {
      if (!ext_is_free(S.first.beta + b)) continue;
      const int cross_count = count_cross_pairs(S.beta_row[b], S.beta_col[b]);
      if (cross_count > 0) global_m = std::min(global_m, cross_count);
    }
    for (int c = 0; c < S.ncorr; c++) {
      if (!ext_is_free(S.first.corr + c)) continue;
      const int cross_count = count_cross_pairs(S.corr_row[c], S.corr_col[c]);
      if (cross_count > 0) global_m = std::min(global_m, cross_count);
    }
  }

  if (global_m == std::numeric_limits<int>::max()) {
    int min_p_minus_1 = std::numeric_limits<int>::max();
    for (int g = 0; g < GROUPS.ngroups; g++) {
      if (GROUPS.structure[g].p >= 2) {
        min_p_minus_1 = std::min(min_p_minus_1, GROUPS.structure[g].p - 1);
      }
    }
    global_m = (min_p_minus_1 == std::numeric_limits<int>::max()) ? 1 : min_p_minus_1;
  }
  return std::max(1, global_m);
}

}  // namespace sa

#endif
