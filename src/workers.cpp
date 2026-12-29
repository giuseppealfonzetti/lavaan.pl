#include "workers.h"

void workers::PairLoglik::operator()(std::size_t BEGIN, std::size_t END) {
  const bool derivatives = order == pairs::Order::gradient;
  const pairs::Reduced reduced(par);
  for (std::size_t i = BEGIN; i < END; i++) {
    const pairs::Pair pair(par, pair_indices[i], derivatives);
    Eigen::VectorXd score = Eigen::VectorXd::Zero(derivatives ? pair.nreduced : 0);
    Eigen::MatrixXd info;
    pairs::pair_loglik(par.structure.items, reduced, data, pair, order, ll, score, info);
    if (!derivatives) continue;
    const std::vector<int> I = pair.parameter_indices();
    const Eigen::VectorXd local = pair.to_local(score);
    for (std::size_t a = 0; a < I.size(); a++) gradient(I[a]) += local(a);
  }
}

void workers::PairLoglik::join(const PairLoglik &O) {
  ll += O.ll;
  gradient += O.gradient;
}

void workers::PairHessian::operator()(std::size_t BEGIN, std::size_t END) {
  constexpr double MAX_CACHED_CELL_ENTRIES = 5e7;
  for (std::size_t r = BEGIN; r < END; r++) {
    const pairs::Pair pair(par, r, true);
    const int nthr = pair.nthr, nlocal = pair.nlocal;
    const bool hessian_order = order == pairs::Order::hessian;
    std::vector<int> I = pair.parameter_indices();

    // cache cell scores of ordinal pairs from tables, within a memory cap
    const bool keep = data.tables && !pair.numeric_k && !pair.numeric_l &&
      static_cast<double>(data.strata.cols()) * par.structure.items.ncell * (nthr + nlocal) <= MAX_CACHED_CELL_ENTRIES;
    if (!hessian_order && !keep) {
      score_index[r] = std::move(I);
      continue;
    }
    Eigen::MatrixXd cells(keep ? nthr + nlocal : 0, keep ? data.strata.cols() * pair.cat_k * pair.cat_l : 0);
    Eigen::MatrixXd info = Eigen::MatrixXd::Zero(hessian_order ? pair.nreduced : 0, hessian_order ? pair.nreduced : 0);
    Eigen::VectorXd score = Eigen::VectorXd::Zero(pair.nreduced);
    double ll = 0.0;
    pairs::pair_loglik(par.structure.items, pairs::Reduced(par), data, pair, order, ll, score, info,
                       keep ? &cells : nullptr);
    cell_scores[r] = std::move(cells);
    if (!hessian_order) {
      score_index[r] = std::move(I);
      continue;
    }
    Eigen::VectorXd local_score = pair.to_local(score);

    // local Hessian, information minus the curvature of the reduced form
    Eigen::MatrixXd local_hessian(nthr + nlocal, nthr + nlocal);
    if (pair.standardised) {
      local_hessian.topLeftCorner(nthr, nthr) = info.topLeftCorner(nthr, nthr);
      local_hessian.topRightCorner(nthr, nlocal) = info.col(nthr).head(nthr) * pair.d_cov.transpose();
      local_hessian.bottomLeftCorner(nlocal, nthr) = local_hessian.topRightCorner(nthr, nlocal).transpose();
      local_hessian.bottomRightCorner(nlocal, nlocal) = info(nthr, nthr) * pair.d_cov * pair.d_cov.transpose() -
        score(nthr) * pairs::cov_hessian(par, pair);
    } else {
      local_hessian = pair.jacobian.transpose() * info * pair.jacobian - pairs::reduced_curvature(par, pair, score);
    }
    // add to the model gradient and Hessian
    const int n_pair_par = nthr + nlocal;
    for (int i = 0; i < n_pair_par; i++) gradient(I[i]) += local_score(i);
    for (int j = 0; j < n_pair_par; j++) {
      const int col = I[j];
      for (int i = 0; i < n_pair_par; i++) hessian(I[i], col) += local_hessian(i, j);
    }
    // keep per pair for the case scores
    score_index[r] = std::move(I);
    pair_gradient[r] = std::move(local_score);
  }
}

void workers::PairHessian::join(const PairHessian &O) {
  hessian += O.hessian;
  gradient += O.gradient;
}

void workers::PairFisher::operator()(std::size_t BEGIN, std::size_t END) {
  const pairs::Reduced reduced(par);
  for (std::size_t idx = BEGIN; idx < END; idx++) {
    const int r = pair_indices[idx];
    const pairs::Pair pair(par, r, true);
    const int nthr = pair.nthr, nlocal = pair.nlocal, n_pair_par = nthr + nlocal;
    const std::vector<int> I = pair.parameter_indices();
    if (mode == FisherMode::matvec) {
      bool any_nonzero = false;
      for (int a = 0; a < n_pair_par; a++) {
        if ((*direction)(I[a]) != 0.0) {
          any_nonzero = true;
          break;
        }
      }
      if (!any_nonzero) continue;
    }
    Eigen::MatrixXd info = Eigen::MatrixXd::Zero(pair.nreduced, pair.nreduced);
    pairs::pair_fisher(par.structure.items, reduced, data, pair, info);

    // full matrix
    if (mode == FisherMode::matrix) {
      Eigen::MatrixXd local_fisher(n_pair_par, n_pair_par);
      if (pair.standardised) {
        local_fisher.topLeftCorner(nthr, nthr) = info.topLeftCorner(nthr, nthr);
        local_fisher.topRightCorner(nthr, nlocal) = info.col(nthr).head(nthr) * pair.d_cov.transpose();
        local_fisher.bottomLeftCorner(nlocal, nthr) = local_fisher.topRightCorner(nthr, nlocal).transpose();
        local_fisher.bottomRightCorner(nlocal, nlocal) = info(nthr, nthr) * pair.d_cov * pair.d_cov.transpose();
      } else {
        local_fisher.noalias() = pair.jacobian.transpose() * info * pair.jacobian;
      }
      for (int j = 0; j < n_pair_par; j++) {
        const int col = I[j];
        for (int i = 0; i < n_pair_par; i++) fisher(I[i], col) += local_fisher(i, j);
      }
    } else if (mode == FisherMode::diagonal) {
      // diagonal only
      if (pair.standardised) {
        for (int a = 0; a < nthr; a++) vector_out(I[a]) += info(a, a);
        const double info_rho = info(nthr, nthr);
        for (int b = 0; b < nlocal; b++) vector_out(I[nthr + b]) += info_rho * pair.d_cov(b) * pair.d_cov(b);
      } else {
        const Eigen::MatrixXd info_jac = info * pair.jacobian;
        for (int a = 0; a < n_pair_par; a++) vector_out(I[a]) += pair.jacobian.col(a).dot(info_jac.col(a));
      }
    } else if (mode == FisherMode::block_diagonal) {
      // diagonal blocks, entries within one block
      Eigen::MatrixXd local_fisher(n_pair_par, n_pair_par);
      if (pair.standardised) {
        local_fisher.topLeftCorner(nthr, nthr) = info.topLeftCorner(nthr, nthr);
        local_fisher.topRightCorner(nthr, nlocal) = info.col(nthr).head(nthr) * pair.d_cov.transpose();
        local_fisher.bottomLeftCorner(nlocal, nthr) = local_fisher.topRightCorner(nthr, nlocal).transpose();
        local_fisher.bottomRightCorner(nlocal, nlocal) = info(nthr, nthr) * pair.d_cov * pair.d_cov.transpose();
      } else {
        local_fisher.noalias() = pair.jacobian.transpose() * info * pair.jacobian;
      }
      for (int j = 0; j < n_pair_par; j++) {
        const int bid = partition->block_id[I[j]];
        const int pos_j = partition->local_pos[I[j]];
        Eigen::MatrixXd &B = block_out[bid];
        for (int i = 0; i < n_pair_par; i++) {
          if (partition->block_id[I[i]] == bid) {
            B(partition->local_pos[I[i]], pos_j) += local_fisher(i, j);
          }
        }
      }
    } else {
      // product with the direction
      if (pair.standardised) {
        Eigen::VectorXd u_red(nthr + 1);
        for (int a = 0; a < nthr; a++) u_red(a) = (*direction)(I[a]);
        double u_rho = 0.0;
        for (int b = 0; b < nlocal; b++) u_rho += pair.d_cov(b) * (*direction)(I[nthr + b]);
        u_red(nthr) = u_rho;
        const Eigen::VectorXd w_red = info * u_red;
        for (int a = 0; a < nthr; a++) vector_out(I[a]) += w_red(a);
        for (int b = 0; b < nlocal; b++) vector_out(I[nthr + b]) += w_red(nthr) * pair.d_cov(b);
      } else {
        Eigen::VectorXd v_local(n_pair_par);
        for (int a = 0; a < n_pair_par; a++) v_local(a) = (*direction)(I[a]);
        const Eigen::VectorXd w_local = pair.jacobian.transpose() * (info * (pair.jacobian * v_local));
        for (int a = 0; a < n_pair_par; a++) vector_out(I[a]) += w_local(a);
      }
    }
  }
}

void workers::PairFisher::join(const PairFisher &O) {
  fisher += O.fisher;
  for (std::size_t b = 0; b < block_out.size(); b++) block_out[b] += O.block_out[b];
  vector_out += O.vector_out;
}

// Add each unit's weighted univariate scores.
// @param ITEMS Item layout.
// @param DATA Group data.
// @param UNIVARIATE_SCORES Score per category, by stratum.
// @param UWEIGHTS Unit weights.
// @param BEGIN First unit.
// @param END One past the last unit.
// @param SCORES Scores, parameters by units.
static void add_univariate_case_scores(const model::Items &ITEMS, const pairs::GroupData &DATA,
                                       const Eigen::Ref<const Eigen::MatrixXd> UNIVARIATE_SCORES,
                                       const Eigen::Ref<const Eigen::VectorXd> UWEIGHTS,
                                       const std::size_t BEGIN, const std::size_t END, Eigen::MatrixXd &SCORES) {
  if (UWEIGHTS.size() == 0 || UNIVARIATE_SCORES.size() == 0) return;
  const int ucells = ITEMS.cat.sum();
  for (std::size_t u = BEGIN; u < END; u++) {
    if (UWEIGHTS(u) == 0.0) continue;
    const int ou = static_cast<int>(DATA.stratum(u)) * ucells;
    for (int k = 0, uk = 0; k < ITEMS.p; uk += ITEMS.cat(k), k++) {
      if (!std::isnan(DATA.responses(u, k))) {
        SCORES.col(u) += UWEIGHTS(u) * UNIVARIATE_SCORES.col(ou + uk + static_cast<int>(DATA.responses(u, k)));
      }
    }
  }
}

void workers::CaseScores::operator()(std::size_t BEGIN, std::size_t END) {
  const model::Items &items = par.structure.items;
  const pairs::Reduced reduced(par);
  pairs::UnitWork W;
  Eigen::VectorXd local_score;
  for (int r = 0; r < items.npairs; r++) {
    const int k = items.pair_k[r], l = items.pair_l[r], ck = items.cat(k), cl = items.cat(l);
    const std::vector<int> &I = score_index[r];
    // cached, one lookup per unit
    if (cell_scores[r].size() > 0) {
      for (std::size_t u = BEGIN; u < END; u++) {
        if (std::isnan(data.responses(u, k)) || std::isnan(data.responses(u, l))) continue;
        const int c = static_cast<int>(data.stratum(u)) * ck * cl +
                      static_cast<int>(data.responses(u, k)) * cl +
                      static_cast<int>(data.responses(u, l));
        for (std::size_t a = 0; a < I.size(); a++) scores(I[a], u) += cell_scores[r](a, c);
      }
      continue;
    }
    // not cached, from the unit rows
    const pairs::Pair pair(par, r, true);
    std::unique_ptr<pairs::Grid> grid;
    if (!pair.numeric_k && !pair.numeric_l) {
      grid.reset(new pairs::Grid(ck, cl, pair.rho, pairs::Order::gradient));
    }
    Eigen::VectorXd score(pair.nreduced);
    for (std::size_t u = BEGIN; u < END; u++) {
      const double yk = data.responses(u, k), yl = data.responses(u, l);
      if (std::isnan(yk) || std::isnan(yl)) continue;
      pairs::unit_loglik(reduced, data, pair, grid.get(), u, pairs::Order::gradient, W);
      pair.unit_score(data.strata.col(static_cast<int>(data.stratum(u))), yk, yl, reduced.scale, W, score);
      pair.to_local_into(score, local_score);
      for (std::size_t a = 0; a < I.size(); a++) scores(I[a], u) += local_score(a);
    }
  }
  add_univariate_case_scores(items, data, univariate_scores, uweights, BEGIN, END, scores);
}

// Saturated parameter index of each reduced-form entry of a pair.
// @param INDEX Saturated parameter positions.
// @param PAIR Pair.
static std::vector<int> saturated_index(const pairs::ReducedIndex &INDEX, const pairs::Pair &PAIR) {
  std::vector<int> idx(PAIR.nreduced);
  for (int a = 0; a < PAIR.cat_k - 1; a++) idx[a] = PAIR.tau_offset_k + a;
  for (int a = 0; a < PAIR.cat_l - 1; a++) idx[PAIR.nloc_k + a] = PAIR.tau_offset_l + a;
  if (PAIR.numeric_k) idx[0] = INDEX.location(PAIR.k);
  if (PAIR.numeric_l) idx[PAIR.nloc_k] = INDEX.location(PAIR.l);
  idx[PAIR.nloc] = INDEX.rho(PAIR.index);
  const int slope_k = PAIR.nloc + 1, slope_l = slope_k + PAIR.nslope_k;
  for (int c = 0; c < INDEX.nx; c++) {
    idx[slope_k + c] = INDEX.slope(c, PAIR.k);
    idx[slope_l + c] = INDEX.slope(c, PAIR.l);
  }
  if (PAIR.numeric_k) idx[slope_k + INDEX.nx] = INDEX.scale(PAIR.k);
  if (PAIR.numeric_l) idx[slope_l + INDEX.nx] = INDEX.scale(PAIR.l);
  return idx;
}

void workers::SaturatedLoglik::operator()(std::size_t BEGIN, std::size_t END) {
  const pairs::ReducedIndex index(items, reduced.slope.cols());
  for (std::size_t r = BEGIN; r < END; r++) {
    const pairs::Pair pair(items, r, rho(r), index.nx);
    const int rr = pair.nloc, m = pair.nreduced;
    const std::vector<int> idx = saturated_index(index, pair);
    Eigen::VectorXd score = Eigen::VectorXd::Zero(order == pairs::Order::value ? 0 : m);
    Eigen::MatrixXd info = Eigen::MatrixXd::Zero(order == pairs::Order::hessian ? m : 0,
                                                 order == pairs::Order::hessian ? m : 0);
    const bool record_patterns = pattern_scores.size() > 0 && !pair.numeric_k && !pair.numeric_l;
    pairs::pair_loglik(items, reduced, data, pair, order, ll, score, info,
                       nullptr, record_patterns ? &pattern_scores : nullptr);
    if (order != pairs::Order::value) {
      for (int i = 0; i < m; i++) gradient(idx[i]) += score(i);
    }
    if (order == pairs::Order::hessian) {
      // item block, item by rho and rho
      for (int j = 0; j < m; j++) {
        if (j == rr) continue;
        for (int i = 0; i < m; i++) {
          if (i != rr) htt(idx[i], idx[j]) += info(i, j);
        }
        htr(idx[j], r) += info(j, rr);
      }
      hrr(r) += info(rr, rr);
    }
  }
}

void workers::SaturatedLoglik::join(const SaturatedLoglik &O) {
  ll += O.ll;
  gradient += O.gradient;
  htt += O.htt;
  htr += O.htr;
  hrr += O.hrr;
}

void workers::SaturatedCaseScores::operator()(std::size_t BEGIN, std::size_t END) {
  const pairs::ReducedIndex index(items, reduced.slope.cols());
  const int nitem = score_tau.rows();
  pairs::UnitWork W;
  for (int r = 0; r < items.npairs; r++) {
    const pairs::Pair pair(items, r, rho(r), index.nx);
    const int k = pair.k, l = pair.l;
    const bool tables = data.tables && !pair.numeric_k && !pair.numeric_l;
    std::unique_ptr<pairs::Grid> grid;
    if (!tables && !pair.numeric_k && !pair.numeric_l) {
      grid.reset(new pairs::Grid(pair.cat_k, pair.cat_l, pair.rho, pairs::Order::gradient));
    }
    const std::vector<int> idx = saturated_index(index, pair);
    Eigen::VectorXd score(pair.nreduced);
    for (std::size_t u = BEGIN; u < END; u++) {
      const double yk = data.responses(u, k), yl = data.responses(u, l);
      if (std::isnan(yk) || std::isnan(yl)) continue;
      const int t = static_cast<int>(data.stratum(u));
      // location score from the pattern table or the unit row
      if (tables) {
        const int sk = static_cast<int>(yk), sl = static_cast<int>(yl);
        W.score = pattern_scores.col(t * items.ncell + pair.cell_offset + sk * pair.cat_l + sl).head(pair.nloc + 1);
      } else {
        pairs::unit_loglik(reduced, data, pair, grid.get(), u, pairs::Order::gradient, W);
      }
      pair.unit_score(data.strata.col(t), yk, yl, reduced.scale, W, score);
      for (int i = 0; i < pair.nreduced; i++) {
        if (idx[i] < nitem) score_tau(idx[i], u) += score(i);
      }
      score_rho(r, u) = score(pair.nloc);
    }
  }
  add_univariate_case_scores(items, data, univariate_scores, uweights, BEGIN, END, score_tau);
}
