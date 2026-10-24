#include "workers.h"

#include <algorithm>
#include <numeric>

using pairs::Order;

template <typename T>
static T get(const Rcpp::List &X, const char *NAME) {
  return Rcpp::as<T>(X[NAME]);
}

static std::size_t pair_grain_size(const std::size_t npairs) {
  return std::max<std::size_t>(1, npairs / 16);
}

// [[Rcpp::export]]
Rcpp::List cpp_pl(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL, const Rcpp::List DATA,
                  const int ORDER = 0) {
  const model::Groups groups(MODEL, DATA);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  // -Inf outside the parameter space
  for (int g = 0; g < groups.ngroups; g++) {
    if (!pars[g].sd.allFinite() ||
        (groups.structure[g].latcov == model::LatCov::direct &&
         (!pars[g].psi.allFinite() || pars[g].psi.llt().info() != Eigen::Success))) {
      return Rcpp::List::create(Rcpp::Named("pl") = R_NegInf,
                                Rcpp::Named("pl_group") = Eigen::VectorXd::Constant(groups.ngroups, R_NegInf),
                                Rcpp::Named("gradient") = Eigen::VectorXd::Constant(groups.d, NA_REAL));
    }
  }
  const Order order = static_cast<Order>(std::clamp(ORDER, 0, 1));
  double ll = 0.0;
  Eigen::VectorXd pl_group(groups.ngroups), gradient = Eigen::VectorXd::Zero(groups.d);
  for (int g = 0; g < groups.ngroups; g++) {
    const pairs::GroupData data(Rcpp::as<Rcpp::List>(DATA[g]));
    const int npairs = groups.structure[g].items.npairs;
    std::vector<int> pair_indices(npairs);
    std::iota(pair_indices.begin(), pair_indices.end(), 0);
    workers::PairLoglik w(pars[g], data, pair_indices, order);
    RcppParallel::parallelReduce(0, pair_indices.size(), w, pair_grain_size(pair_indices.size()));
    Eigen::MatrixXd hd, ud;
    pairs::add_univariate(pars[g], data, order, w.ll, w.gradient, hd, ud);
    pl_group(g) = w.ll;
    ll += w.ll;
    if (order != Order::value) {
      gradient.segment(groups.parameter_offset[g], groups.structure[g].d_user) = pars[g].to_user(w.gradient);
    }
  }
  return Rcpp::List::create(Rcpp::Named("pl") = ll, Rcpp::Named("pl_group") = pl_group,
                            Rcpp::Named("gradient") = gradient);
}

static Eigen::MatrixXd aggregate_cluster_scores(
    const Eigen::Ref<const Eigen::MatrixXd> CASE_SCORES,
    const Rcpp::List &DATA_G
) {
  const Eigen::Map<Eigen::VectorXi> pattern_id = Rcpp::as<Eigen::Map<Eigen::VectorXi>>(DATA_G["OBS_PATTERN"]);
  const Eigen::Map<Eigen::VectorXi> cluster_id = Rcpp::as<Eigen::Map<Eigen::VectorXi>>(DATA_G["OBS_CLUSTER"]);
  const Eigen::Map<Eigen::VectorXd> obs_weight = Rcpp::as<Eigen::Map<Eigen::VectorXd>>(DATA_G["OBS_WEIGHT"]);
  const int n_clusters = Rcpp::as<int>(DATA_G["NCLUSTERS"]);
  Eigen::MatrixXd totals = Eigen::MatrixXd::Zero(CASE_SCORES.rows(), n_clusters);
  for (int i = 0; i < pattern_id.size(); i++) {
    totals.col(cluster_id(i)) += obs_weight(i) * CASE_SCORES.col(pattern_id(i));
  }
  const Eigen::VectorXd mean_col = totals.rowwise().mean();
  totals.colwise() -= mean_col;
  totals *= std::sqrt(static_cast<double>(n_clusters) / (n_clusters - 1.0));
  return totals;
}

// Case scores summed within clusters and centred, or scaled by the score
// weights without clusters.
// @param CASE_SCORES Scores, parameters by patterns.
// @param DATA_G Group data.
static Eigen::MatrixXd weight_scores(const Eigen::Ref<const Eigen::MatrixXd> CASE_SCORES, const Rcpp::List &DATA_G) {
  if (Rcpp::as<int>(DATA_G["NCLUSTERS"]) > 0) return aggregate_cluster_scores(CASE_SCORES, DATA_G);
  return CASE_SCORES * get<Eigen::VectorXd>(DATA_G, "JWEIGHTS").asDiagonal();
}

// [[Rcpp::export]]
Rcpp::List cpp_scores(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL,
                      const Rcpp::List DATA) {
  const model::Groups groups(MODEL, DATA);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  Rcpp::List group_scores(groups.ngroups);
  for (int g = 0; g < groups.ngroups; g++) {
    const model::Structure &S = groups.structure[g];
    const model::Items &items = S.items;
    const Rcpp::List data_g = DATA[g];
    const pairs::GroupData data(data_g);
    std::vector<Eigen::MatrixXd> cell_scores(items.npairs);
    std::vector<std::vector<int>> score_index(items.npairs);
    std::vector<Eigen::VectorXd> pair_gradient(items.npairs);
    workers::PairHessian hw(pars[g], data, Order::gradient, cell_scores, score_index, pair_gradient);
    RcppParallel::parallelReduce(0, items.npairs, hw, pair_grain_size(items.npairs));
    double ll = 0.0;
    Eigen::MatrixXd univariate_scores = Eigen::MatrixXd::Zero(S.d, data.ufreq.size());
    pairs::add_univariate(pars[g], data, Order::gradient, ll, hw.gradient, hw.hessian, univariate_scores);
    const Eigen::VectorXd uweights = get<Eigen::VectorXd>(data_g, "UWEIGHTS");
    Eigen::MatrixXd pattern_case_scores = Eigen::MatrixXd::Zero(S.d, data.responses.rows());
    workers::CaseScores cw(pars[g], data, cell_scores, score_index, univariate_scores, uweights, pattern_case_scores);
    RcppParallel::parallelFor(0, data.responses.rows(), cw, 256);
    const Eigen::MatrixXd user_pattern_scores = pars[g].to_user(pattern_case_scores);
    const Eigen::Map<Eigen::VectorXi> pattern_id = Rcpp::as<Eigen::Map<Eigen::VectorXi>>(data_g["OBS_PATTERN"]);
    const Eigen::Map<Eigen::VectorXd> obs_weight = Rcpp::as<Eigen::Map<Eigen::VectorXd>>(data_g["OBS_WEIGHT"]);
    Eigen::MatrixXd obs_scores(pattern_id.size(), S.d_user);
    for (int i = 0; i < pattern_id.size(); i++) {
      obs_scores.row(i) = obs_weight(i) * user_pattern_scores.col(pattern_id(i)).transpose();
    }
    group_scores[g] = obs_scores;
  }
  return group_scores;
}

// [[Rcpp::export]]
Rcpp::List cpp_sandwich(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL,
                        const Rcpp::List DATA, const bool PAIRVAR = false) {
  const model::Groups groups(MODEL, DATA);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  const int d = groups.d;
  Eigen::MatrixXd H = Eigen::MatrixXd::Zero(d, d), J = Eigen::MatrixXd::Zero(d, d);
  Eigen::MatrixXd pairvar = PAIRVAR ? Eigen::MatrixXd::Zero(d, d) : Eigen::MatrixXd();
  Eigen::VectorXd gradient = Eigen::VectorXd::Zero(d);
  for (int g = 0; g < groups.ngroups; g++) {
    const model::Structure &S = groups.structure[g];
    const model::Items &items = S.items;
    const int off = groups.parameter_offset[g];
    const Rcpp::List data_g = DATA[g];
    const pairs::GroupData data(data_g);
    std::vector<Eigen::MatrixXd> cell_scores(items.npairs);
    std::vector<std::vector<int>> score_index(items.npairs);
    std::vector<Eigen::VectorXd> pair_gradient(items.npairs);
    workers::PairHessian hw(pars[g], data, Order::hessian, cell_scores, score_index, pair_gradient);
    RcppParallel::parallelReduce(0, items.npairs, hw, pair_grain_size(items.npairs));
    double ll = 0.0;
    Eigen::MatrixXd univariate_scores = Eigen::MatrixXd::Zero(S.d, data.ufreq.size());
    pairs::add_univariate(pars[g], data, Order::hessian, ll, hw.gradient, hw.hessian, univariate_scores);

    const Eigen::VectorXd uweights = get<Eigen::VectorXd>(data_g, "UWEIGHTS");
    Eigen::MatrixXd case_scores = Eigen::MatrixXd::Zero(S.d, data.responses.rows());
    workers::CaseScores cw(pars[g], data, cell_scores, score_index, univariate_scores, uweights, case_scores);
    RcppParallel::parallelFor(0, data.responses.rows(), cw, 256);
    const Eigen::MatrixXd weighted_user = pars[g].to_user(weight_scores(case_scores, data_g));
    H.block(off, off, S.d_user, S.d_user) = pars[g].hessian_to_user(hw.hessian, hw.gradient) / groups.n;
    J.block(off, off, S.d_user, S.d_user) = weighted_user * weighted_user.transpose() / groups.n;
    gradient.segment(off, S.d_user) = pars[g].to_user(hw.gradient);
    if (PAIRVAR) {
      Eigen::MatrixXd univariate_items = Eigen::MatrixXd::Zero(S.d, S.p), pair_items = Eigen::MatrixXd::Zero(S.d, S.p);
      Eigen::MatrixXd pv = Eigen::MatrixXd::Zero(S.d, S.d);
      const int ucells = items.cat.sum();
      for (int t = 0; t < data.strata.cols() && data.ufreq.size() > 0; t++) {
        for (int k = 0, uk = 0; k < S.p; uk += items.cat(k), k++) {
          univariate_items.col(k) += univariate_scores.middleCols(t * ucells + uk, items.cat(k)) *
                                     data.ufreq.segment(t * ucells + uk, items.cat(k));
        }
      }
      for (int r = 0; r < items.npairs; r++) {
        const std::vector<int> &I = score_index[r];
        const Eigen::VectorXd &s = pair_gradient[r];
        for (std::size_t a = 0; a < I.size(); a++) {
          pair_items(I[a], items.pair_k[r]) += s(a);
          pair_items(I[a], items.pair_l[r]) += s(a);
          for (std::size_t b = 0; b < I.size(); b++) pv(I[a], I[b]) += s(a) * s(b);
        }
      }
      if (S.p > 1) {
        const Eigen::MatrixXd cross = pair_items * univariate_items.transpose();
        const Eigen::VectorXd u = univariate_items.rowwise().sum();
        const double m = S.p - 1.0;
        pv += (cross + cross.transpose()) / m +
              ((S.p - 2.0) * univariate_items * univariate_items.transpose() + u * u.transpose()) / (m * m);
      }
      pairvar.block(off, off, S.d_user, S.d_user) = pars[g].to_user_symmetric(pv);
    }
  }
  return Rcpp::List::create(Rcpp::Named("H") = H, Rcpp::Named("J") = J, Rcpp::Named("gradient") = gradient,
                            Rcpp::Named("pairvar") = pairvar);
}

// [[Rcpp::export]]
Rcpp::List cpp_reduced_form(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL,
                            const Rcpp::List DATA) {
  const model::Groups groups(MODEL, DATA);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  int nitem = 0;
  for (int g = 0; g < groups.ngroups; g++) {
    nitem += pairs::ReducedIndex(groups.structure[g].items, groups.structure[g].nx).size;
  }
  Eigen::VectorXd rho(groups.npairs), tau(nitem);
  Eigen::MatrixXd jacobian = Eigen::MatrixXd::Zero(groups.npairs, groups.d);
  Eigen::MatrixXd tau_jacobian = Eigen::MatrixXd::Zero(nitem, groups.d);
  auto put = [](const pairs::Pair &PAIR, const int ROW, const int E, Eigen::MatrixXd &OUTPUT) {
    const std::vector<int> I = PAIR.parameter_indices();
    const Eigen::VectorXd v = PAIR.to_local(Eigen::VectorXd::Unit(PAIR.nreduced, E));
    for (std::size_t a = 0; a < I.size(); a++) OUTPUT(ROW, I[a]) += v(a);
  };
  for (int g = 0, ot = 0; g < groups.ngroups; g++) {
    const model::Structure &S = groups.structure[g];
    const model::Matrices &par = pars[g];
    const pairs::ReducedIndex index(S.items, S.nx);
    const int off = groups.parameter_offset[g];
    const int g_pairs = S.items.npairs;
    Eigen::MatrixXd ext = Eigen::MatrixXd::Zero(g_pairs, S.d);
    Eigen::MatrixXd tau_ext = Eigen::MatrixXd::Zero(index.size, S.d);
    tau.segment(ot, S.items.nthr) = par.tau_std;
    for (int r = 0; r < g_pairs; r++) {
      const pairs::Pair pair(par, r, true);
      rho(groups.pair_offset[g] + r) = pair.rho;
      put(pair, r, pair.nloc, ext);
    }
    for (int k = 0; k < S.p; k++) {
      const pairs::Pair item(par, -1, true, k);
      for (int a = 0; a < item.cat_k - 1; a++) put(item, S.items.tau_offset(k) + a, a, tau_ext);
      for (int c = 0; c < S.nx; c++) {
        const int row = index.slope(c, k);
        tau(ot + row) = par.pi_std(k, c);
        put(item, row, item.nloc + 1 + c, tau_ext);
      }
      if (item.numeric_k) {
        tau(ot + index.location(k)) = par.location(k);
        tau(ot + index.scale(k)) = par.scale(k);
        put(item, index.location(k), 0, tau_ext);
        put(item, index.scale(k), item.nloc + 1 + S.nx, tau_ext);
      }
    }
    jacobian.block(groups.pair_offset[g], off, g_pairs, S.d_user) = par.to_user(ext.transpose()).transpose();
    tau_jacobian.block(ot, off, index.size, S.d_user) = par.to_user(tau_ext.transpose()).transpose();
    ot += index.size;
  }
  return Rcpp::List::create(Rcpp::Named("rho") = rho, Rcpp::Named("jacobian") = jacobian, Rcpp::Named("tau") = tau,
                            Rcpp::Named("tau_jacobian") = tau_jacobian);
}

// Trace terms of the saturated PLRT moments, tr(M) and tr(M M), with M the
// weighted scores' outer product times the inverse Hessian.
// @param HTT Item block of the Hessian.
// @param HTR Item by correlation block.
// @param DINV Inverse of the correlation diagonal, 0 where it is 0.
// @param HSCHUR Schur complement of the correlation block.
// @param SCORE_TAU Weighted item scores.
// @param SCORE_RHO Weighted correlation scores.
// @param FULL Over all parameters, not only the correlations.
static Eigen::Vector2d saturated_traces(const Eigen::MatrixXd &HTT, const Eigen::MatrixXd &HTR,
                                        const Eigen::VectorXd &DINV, const Eigen::MatrixXd &HSCHUR,
                                        const Eigen::MatrixXd &SCORE_TAU, const Eigen::MatrixXd &SCORE_RHO,
                                        const bool FULL) {
  const Eigen::LDLT<Eigen::MatrixXd> schur_ldlt(HSCHUR);
  Eigen::MatrixXd M;
  if (FULL) {
    const int rows = SCORE_TAU.rows() + SCORE_RHO.rows();
    Eigen::MatrixXd S(rows, SCORE_TAU.cols()), X(rows, SCORE_TAU.cols());
    S << SCORE_TAU, SCORE_RHO;
    const Eigen::MatrixXd xt = schur_ldlt.solve(SCORE_TAU - HTR * (DINV.asDiagonal() * SCORE_RHO));
    X << xt, DINV.asDiagonal() * (SCORE_RHO - HTR.transpose() * xt);
    M = (S.cols() <= S.rows()) ? Eigen::MatrixXd(S.transpose() * X) : Eigen::MatrixXd(X * S.transpose());
  } else {
    const Eigen::LDLT<Eigen::MatrixXd> htt_ldlt(HTT);
    const Eigen::MatrixXd U = SCORE_RHO - HTR.transpose() * htt_ldlt.solve(SCORE_TAU);
    const Eigen::MatrixXd Ud = DINV.asDiagonal() * U;
    const Eigen::MatrixXd AinvU = Ud + DINV.asDiagonal() * (HTR.transpose() * schur_ldlt.solve(HTR * Ud));
    M = (U.cols() <= U.rows()) ? Eigen::MatrixXd(U.transpose() * AinvU) : Eigen::MatrixXd(AinvU * U.transpose());
  }
  return Eigen::Vector2d(M.trace(), M.cwiseProduct(M.transpose()).sum());
}

// [[Rcpp::export]]
Rcpp::List cpp_saturated(const Eigen::Map<Eigen::VectorXd> ITEM_PARAMETERS, const Eigen::Map<Eigen::VectorXd> RHO,
                         const Rcpp::List DATA, const int ORDER, const bool SCORES = false,
                         const bool TRACES = false, const bool FULL = false) {
  const model::Items items(get<Eigen::VectorXd>(DATA, "CAT"));
  const pairs::GroupData data(DATA);
  const bool case_scores = SCORES || TRACES;
  const Order order = static_cast<Order>(TRACES ? 2 : case_scores ? std::max(ORDER, 1) : ORDER);
  const int nx = data.strata.rows(), nthr = items.nthr, nitem = ITEM_PARAMETERS.size(), ucells = items.cat.sum();
  const pairs::ReducedIndex index(items, nx);
  const Eigen::VectorXd tau = ITEM_PARAMETERS.head(nthr);
  const Eigen::MatrixXd slope = Eigen::Map<const Eigen::MatrixXd>(ITEM_PARAMETERS.data() + nthr, items.p, nx);
  Eigen::VectorXd location = Eigen::VectorXd::Zero(items.p), scale = Eigen::VectorXd::Ones(items.p);
  for (int k = 0; k < items.p; k++) {
    if (items.numeric_index(k) < 0) continue;
    location(k) = ITEM_PARAMETERS(index.location(k));
    scale(k) = ITEM_PARAMETERS(index.scale(k));
  }
  const pairs::Reduced reduced(tau, slope, location, scale);

  const bool keep = case_scores && data.tables;
  Eigen::MatrixXd pattern_scores = Eigen::MatrixXd::Zero(
    keep ? 2 * items.cat.maxCoeff() - 1 : 0, keep ? data.strata.cols() * items.ncell : 0);
  workers::SaturatedLoglik sat(items, data, reduced, RHO, nitem, order, pattern_scores);
  RcppParallel::parallelReduce(0, items.npairs, sat, pair_grain_size(items.npairs));
  Eigen::MatrixXd univariate_scores = Eigen::MatrixXd::Zero(case_scores ? nitem : 0,
                                                            case_scores ? data.ufreq.size() : 0);
  for (int t = 0; t < data.strata.cols() && data.ufreq.size() > 0; t++) {
    const auto xt = data.strata.col(t);
    const Eigen::VectorXd shift = slope * xt;
    Eigen::VectorXd tau_t = tau;
    for (int k = 0; k < items.p; k++) tau_t.segment(items.tau_offset(k), items.cat(k) - 1).array() -= shift(k);
    Eigen::VectorXd gu = Eigen::VectorXd::Zero(nthr);
    Eigen::MatrixXd hu = Eigen::MatrixXd::Zero(order == Order::hessian ? nthr : 0, order == Order::hessian ? nthr : 0);
    Eigen::MatrixXd us = Eigen::MatrixXd::Zero(case_scores ? nthr : 0, case_scores ? ucells : 0);
    pairs::univariate_margins(tau_t, items, data.ufreq.segment(t * ucells, ucells), order, sat.ll, gu, hu, us);
    if (order == Order::value) continue;
    for (int k = 0, uk = 0; k < items.p; uk += items.cat(k), k++) {
      const int m = items.cat(k) - 1, tk = items.tau_offset(k);
      std::vector<int> idx(m + nx);
      for (int a = 0; a < m; a++) idx[a] = tk + a;
      for (int c = 0; c < nx; c++) idx[m + c] = index.slope(c, k);
      Eigen::MatrixXd Jk = Eigen::MatrixXd::Zero(m, m + nx);
      Jk.leftCols(m).setIdentity();
      Jk.rightCols(nx).rowwise() = -xt.transpose();
      const Eigen::VectorXd gl = Jk.transpose() * gu.segment(tk, m);
      for (int a = 0; a < m + nx; a++) sat.gradient(idx[a]) += gl(a);
      for (int c = 0; c < items.cat(k) && case_scores; c++) {
        const Eigen::VectorXd sl = Jk.transpose() * us.block(tk, uk + c, m, 1);
        for (int a = 0; a < m + nx; a++) univariate_scores(idx[a], t * ucells + uk + c) += sl(a);
      }
      if (order != Order::hessian) continue;
      const Eigen::MatrixXd HL = Jk.transpose() * hu.block(tk, tk, m, m) * Jk;
      for (int b = 0; b < m + nx; b++) {
        for (int a = 0; a < m + nx; a++) sat.htt(idx[a], idx[b]) += HL(a, b);
      }
    }
  }

  // Schur complement of the correlation block
  const Eigen::VectorXd dinv = (sat.hrr.array().abs() > 0.0).select(sat.hrr.cwiseInverse(), 0.0);
  const Eigen::MatrixXd hschur = sat.htt - sat.htr * dinv.asDiagonal() * sat.htr.transpose();
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("ll") = sat.ll, Rcpp::Named("gradient") = sat.gradient,
    Rcpp::Named("htt") = sat.htt, Rcpp::Named("htr") = sat.htr, Rcpp::Named("hrr") = sat.hrr,
    Rcpp::Named("hschur") = hschur
  );
  if (case_scores) {
    const Eigen::VectorXd uweights = get<Eigen::VectorXd>(DATA, "UWEIGHTS");
    Eigen::MatrixXd score_tau = Eigen::MatrixXd::Zero(nitem, data.responses.rows());
    Eigen::MatrixXd score_rho = Eigen::MatrixXd::Zero(items.npairs, data.responses.rows());
    workers::SaturatedCaseScores cases(items, data, reduced, RHO, pattern_scores, univariate_scores,
                                       uweights, score_tau, score_rho);
    RcppParallel::parallelFor(0, data.responses.rows(), cases, 256);
    if (SCORES) {
      out["st"] = score_tau;
      out["sr"] = score_rho;
    }
    if (TRACES) {
      out["traces"] = saturated_traces(sat.htt, sat.htr, dinv, hschur, weight_scores(score_tau, DATA),
                                       weight_scores(score_rho, DATA), FULL);
    }
  }
  return out;
}

// Pairwise frequencies: weighted frequencies of bivariate response patterns
// (pairs (k, l) with l < k, ordered by k, categories of k then l, by stratum).
// [[Rcpp::export]]
Eigen::VectorXd cpp_pairs_freq(const Eigen::Map<Eigen::MatrixXd> Y, const Eigen::Map<Eigen::VectorXd> CAT,
                               const Rcpp::NumericVector WEIGHTS = Rcpp::NumericVector::create(),
                               const Rcpp::NumericVector STRATA = Rcpp::NumericVector::create()) {
  const model::Items items(CAT);
  const Eigen::VectorXd w = WEIGHTS.size() > 0 ? Rcpp::as<Eigen::VectorXd>(WEIGHTS) : Eigen::VectorXd::Ones(Y.rows());
  const int ns = STRATA.size() > 0 ? static_cast<int>(Rcpp::max(STRATA)) + 1 : 1;
  Eigen::VectorXd freq = Eigen::VectorXd::Zero(ns * items.ncell);
  for (int r = 0; r < items.npairs; r++) {
    const int k = items.pair_k[r], l = items.pair_l[r];
    if (items.cat(k) == 1 || items.cat(l) == 1) continue;
    for (int i = 0; i < Y.rows(); i++) {
      if (std::isnan(Y(i, k)) || std::isnan(Y(i, l))) continue;
      const int o = STRATA.size() > 0 ? static_cast<int>(STRATA[i]) * items.ncell : 0;
      freq(o + items.cell_offset[r] + static_cast<int>(Y(i, k)) * items.cat(l) + static_cast<int>(Y(i, l))) += w(i);
    }
  }
  return freq;
}
