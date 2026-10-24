#include "pairs.h"

#include <algorithm>
#include <limits>

namespace {

// floor on cell probabilities
constexpr double MIN_CELL_PROB = 1e-15;

}

pairs::GroupData::GroupData(const Rcpp::List DATA)
  : freq(Rcpp::as<Eigen::Map<Eigen::VectorXd>>(DATA["FREQ"])),
    ufreq(Rcpp::as<Eigen::Map<Eigen::VectorXd>>(DATA["UFREQ"])),
    stratum(Rcpp::as<Eigen::Map<Eigen::VectorXd>>(DATA["STRATUM"])),
    weights(Rcpp::as<Eigen::Map<Eigen::VectorXd>>(DATA["WEIGHTS"])),
    strata(Rcpp::as<Eigen::Map<Eigen::MatrixXd>>(DATA["STRATA"])),
    responses(Rcpp::as<Eigen::Map<Eigen::MatrixXd>>(DATA["Y"])),
    tables(Rcpp::as<bool>(DATA["TABLES"])),
    total_weight(weights.sum()),
    has_missing(responses.array().isNaN().any()) {}

pairs::Grid::Grid(const int CAT_K, const int CAT_L, const double RHO, const Order ORDER)
  : cat_k(CAT_K),
    cat_l(CAT_L),
    order(ORDER),
    bvnorm(RHO) {
  // open outer bounds
  const double inf = std::numeric_limits<double>::infinity();
  bound_k.resize(cat_k + 1);
  bound_l.resize(cat_l + 1);
  cdf_k.resize(cat_k + 1);
  cdf_l.resize(cat_l + 1);
  bound_k(0) = bound_l(0) = -inf;
  bound_k(cat_k) = bound_l(cat_l) = inf;
  cdf_k(0) = cdf_l(0) = 0.0;
  cdf_k(cat_k) = cdf_l(cat_l) = 1.0;
  cdf = Eigen::MatrixXd::Zero(cat_k + 1, cat_l + 1);
  if (order == Order::value) return;
  // derivative grids
  density_k.resize(cat_k + 1);
  density_l.resize(cat_l + 1);
  cdf_a = cdf_b = cdf_rho = Eigen::MatrixXd::Zero(cat_k + 1, cat_l + 1);
  if (order == Order::hessian) {
    cdf_aa = cdf_bb = cdf_ab = cdf_arho = cdf_brho = cdf_rhorho = Eigen::MatrixXd::Zero(cat_k + 1, cat_l + 1);
  }
}

void pairs::Grid::fill(const Eigen::Ref<const Eigen::VectorXd> TAU, const int TAU_K, const int TAU_L,
                       const double SHIFT_K, const double SHIFT_L, const int S0, const int S1,
                       const int T0, const int T1) {
  const int s_end = std::min(S1, cat_k - 1);
  const int t_end = std::min(T1, cat_l - 1);
  // bounds and univariate cdf
  for (int s = S0; s <= s_end; s++) {
    bound_k(s) = TAU(TAU_K + s - 1) - SHIFT_K;
    cdf_k(s) = binorm::normal_cdf(bound_k(s));
  }
  for (int t = T0; t <= t_end; t++) {
    bound_l(t) = TAU(TAU_L + t - 1) - SHIFT_L;
    cdf_l(t) = binorm::normal_cdf(bound_l(t));
  }
  // bivariate cdf, univariate on the open edges
  for (int s = S0; s <= S1; s++) {
    for (int t = T0; t <= T1; t++) {
      if (s == cat_k && t == cat_l) cdf(s, t) = 1.0;
      else if (s == cat_k) cdf(s, t) = cdf_l(t);
      else if (t == cat_l) cdf(s, t) = cdf_k(s);
      else cdf(s, t) = bvnorm.cdf(bound_k(s), bound_l(t), cdf_k(s), cdf_l(t));
    }
  }
  if (order == Order::value) return;

  // derivatives in the two bounds and rho
  const double rho = bvnorm.rho, var_cond = bvnorm.one_minus_rho_sq, sd_cond = bvnorm.sd_cond;
  for (int s = S0; s <= s_end; s++) density_k(s) = binorm::normal_pdf(bound_k(s));
  for (int t = T0; t <= t_end; t++) density_l(t) = binorm::normal_pdf(bound_l(t));
  const bool need_hessian = order == Order::hessian;
  for (int s = S0; s <= S1; s++) {
    for (int t = T0; t <= T1; t++) {
      const bool finite_a = s < cat_k;
      const bool finite_b = t < cat_l;
      const double a = bound_k(s);
      const double b = bound_l(t);
      double f2 = 0.0;
      if (finite_a && finite_b) {
        f2 = bvnorm.pdf(a, b);
        cdf_rho(s, t) = f2;
        if (need_hessian) {
          cdf_ab(s, t) = f2;
          cdf_arho(s, t) = -f2 * (a - rho * b) / var_cond;
          cdf_brho(s, t) = -f2 * (b - rho * a) / var_cond;
          cdf_rhorho(s, t) = f2 * (rho / var_cond + a * b / var_cond -
                                   rho * (a * a - 2.0 * rho * a * b + b * b) / (var_cond * var_cond));
        }
      }
      if (finite_a) {
        const double pa = density_k(s);
        cdf_a(s, t) = finite_b ? pa * binorm::normal_cdf((b - rho * a) / sd_cond) : pa;
        if (need_hessian) cdf_aa(s, t) = -a * cdf_a(s, t) - (finite_b ? rho * f2 : 0.0);
      }
      if (finite_b) {
        const double pb = density_l(t);
        cdf_b(s, t) = finite_a ? pb * binorm::normal_cdf((a - rho * b) / sd_cond) : pb;
        if (need_hessian) cdf_bb(s, t) = -b * cdf_b(s, t) - (finite_a ? rho * f2 : 0.0);
      }
    }
  }
}

double pairs::Grid::cell_probability(const int SK, const int SL, Eigen::VectorXd &GRADIENT,
                                     Eigen::MatrixXd &HESSIAN) const {
  const double raw_pe = cdf(SK + 1, SL + 1) - cdf(SK + 1, SL) - cdf(SK, SL + 1) + cdf(SK, SL);
  const double pe = std::max(raw_pe, MIN_CELL_PROB);
  if (order == Order::value) return pe;

  // signed sum over the four corners of the cell
  const int rho_pos = cat_k + cat_l - 2;
  GRADIENT.setZero(rho_pos + 1);
  if (order == Order::hessian) HESSIAN.setZero(rho_pos + 1, rho_pos + 1);
  for (int e = 0; e < 2; e++) {
    for (int f = 0; f < 2; f++) {
      const int s = SK + 1 - e, t = SL + 1 - f;
      const double sign = (e == f) ? 1.0 : -1.0;
      const int pos_k = (s > 0 && s < cat_k) ? s - 1 : -1;
      const int pos_l = (t > 0 && t < cat_l) ? cat_k - 2 + t : -1;
      if (pos_k >= 0) GRADIENT(pos_k) += sign * cdf_a(s, t);
      if (pos_l >= 0) GRADIENT(pos_l) += sign * cdf_b(s, t);
      GRADIENT(rho_pos) += sign * cdf_rho(s, t);
      if (order != Order::hessian) continue;
      if (pos_k >= 0) {
        HESSIAN(pos_k, pos_k) += sign * cdf_aa(s, t);
        HESSIAN(pos_k, rho_pos) += sign * cdf_arho(s, t);
        HESSIAN(rho_pos, pos_k) += sign * cdf_arho(s, t);
      }
      if (pos_l >= 0) {
        HESSIAN(pos_l, pos_l) += sign * cdf_bb(s, t);
        HESSIAN(pos_l, rho_pos) += sign * cdf_brho(s, t);
        HESSIAN(rho_pos, pos_l) += sign * cdf_brho(s, t);
      }
      if (pos_k >= 0 && pos_l >= 0) {
        HESSIAN(pos_k, pos_l) += sign * cdf_ab(s, t);
        HESSIAN(pos_l, pos_k) += sign * cdf_ab(s, t);
      }
      HESSIAN(rho_pos, rho_pos) += sign * cdf_rhorho(s, t);
    }
  }
  return pe;
}

// Gradient of row_a' Psi row_b in the local parameters.
// @param PAR Model matrices.
// @param FIRST_CORR Local position of the first correlation.
// @param D_A Jacobian of row a.
// @param D_B Jacobian of row b.
// @param ROW_A Row a.
// @param ROW_B Row b.
// @param CHOL_A Row a times the Cholesky factor.
// @param CHOL_B Row b times the Cholesky factor.
static Eigen::VectorXd row_product_gradient(const model::Matrices &PAR, const int FIRST_CORR,
                                            const Eigen::MatrixXd &D_A, const Eigen::MatrixXd &D_B,
                                            const Eigen::VectorXd &ROW_A, const Eigen::VectorXd &ROW_B,
                                            const Eigen::VectorXd &CHOL_A, const Eigen::VectorXd &CHOL_B) {
  const model::Structure &S = PAR.structure;
  Eigen::VectorXd g;
  // loadings and regressions, then correlations and log sds
  if (S.latcov == model::LatCov::direct) {
    g = D_A.transpose() * (PAR.psi * ROW_B) + D_B.transpose() * (PAR.psi * ROW_A);
    for (int a = 0; a < S.ncorr; a++) {
      g(FIRST_CORR + a) = ROW_A(S.corr_row[a]) * ROW_B(S.corr_col[a]) + ROW_A(S.corr_col[a]) * ROW_B(S.corr_row[a]);
    }
    for (int v = 0; v < S.nvar; v++) {
      const int h = S.logsd_factor[v];
      g(FIRST_CORR + S.ncorr + v) = 2.0 * PAR.sd(h) * PAR.sd(h) * ROW_A(h) * ROW_B(h);
    }
  } else {
    g = D_A.transpose() * PAR.sd.cwiseProduct(PAR.chol.transpose() * CHOL_B) +
        D_B.transpose() * PAR.sd.cwiseProduct(PAR.chol.transpose() * CHOL_A);
    for (int a = 0; a < S.ncorr; a++) {
      g(FIRST_CORR + a) = ROW_A(S.corr_col[a]) * PAR.dchol.col(a).dot(CHOL_B) +
                          ROW_B(S.corr_col[a]) * PAR.dchol.col(a).dot(CHOL_A);
    }
    for (int v = 0; v < S.nvar; v++) {
      const int h = S.logsd_factor[v];
      g(FIRST_CORR + S.ncorr + v) = ROW_A(h) * PAR.chol.col(h).dot(CHOL_B) +
                                    ROW_B(h) * PAR.chol.col(h).dot(CHOL_A);
    }
  }
  return g;
}

void pairs::Pair::set_reduced_dims(const int NX) {
  nx = NX;
  nthr = cat_k + cat_l - 2;
  numeric_k = cat_k == 1;
  numeric_l = cat_l == 1;
  nloc_k = numeric_k ? 1 : cat_k - 1;
  nloc_l = numeric_l ? 1 : cat_l - 1;
  nloc = nloc_k + nloc_l;
  nslope_k = nx + numeric_k;
  nslope_l = nx + numeric_l;
  nreduced = nloc + 1 + nslope_k + nslope_l;
}

pairs::Pair::Pair(const model::Items &ITEMS, const int INDEX, const double RHO, const int NX)
  : index(INDEX),
    k(ITEMS.pair_k[INDEX]),
    l(ITEMS.pair_l[INDEX]),
    cat_k(ITEMS.cat(k)),
    cat_l(ITEMS.cat(l)),
    tau_offset_k(ITEMS.tau_offset(k)),
    tau_offset_l(ITEMS.tau_offset(l)),
    cell_offset(ITEMS.cell_offset[INDEX]),
    rho(RHO) {
  set_reduced_dims(NX);
}

pairs::Pair::Pair(const model::Matrices &PAR, const int INDEX, const bool DERIVATIVES, const int ITEM)
  : index(INDEX) {
  const model::Structure &S = PAR.structure;
  const model::Items &items = S.items;
  standardised = S.standardised;
  k = ITEM >= 0 ? ITEM : items.pair_k[index];
  l = ITEM >= 0 ? ITEM : items.pair_l[index];
  cat_k = items.cat(k);
  cat_l = items.cat(l);
  tau_offset_k = items.tau_offset(k);
  tau_offset_l = items.tau_offset(l);
  set_reduced_dims(S.nx);
  cell_offset = ITEM >= 0 ? 0 : items.cell_offset[index];
  const int rescov_index = ITEM >= 0 ? -1 : S.rescov_index(k, l);

  // loading rows and covariance
  if (S.latcov == model::LatCov::direct) {
    row_k = PAR.lambda_ib_inv.row(k).transpose();
    row_l = PAR.lambda_ib_inv.row(l).transpose();
    rho = PAR.lambda_ib_inv_psi.row(k).dot(PAR.lambda_ib_inv.row(l)) + PAR.rescov(k, l);
  } else {
    row_k = PAR.scaled_lambda_ib_inv.row(k).transpose();
    row_l = PAR.scaled_lambda_ib_inv.row(l).transpose();
    chol_row_k = PAR.chol_scaled_lambda.row(k).transpose();
    chol_row_l = PAR.chol_scaled_lambda.row(l).transpose();
    rho = chol_row_k.dot(chol_row_l) + PAR.rescov(k, l);
  }
  cov = rho;
  if (!standardised) rho *= PAR.scale(k) * PAR.scale(l);
  if (!DERIVATIVES) return;

  // local layout, loadings, correlations, sds, regressions, residual covariance
  const int nload_k = S.lambda_index[k].size();
  const int nload_l = S.lambda_index[l].size();
  first_corr = nload_k + nload_l;
  first_beta = first_corr + S.ncorr + S.nvar;
  nlocal = ncov_local = first_beta + S.nreg + (rescov_index >= 0);
  theta_index = S.lambda_index[k];
  theta_index.insert(theta_index.end(), S.lambda_index[l].begin(), S.lambda_index[l].end());
  for (int a = S.first.corr; a < S.first.beta + S.nreg; a++) theta_index.push_back(a);
  if (rescov_index >= 0) theta_index.push_back(rescov_index);

  // covariance gradient
  d_lambda_row_k = Eigen::MatrixXd::Zero(S.q, nlocal);
  d_lambda_row_l = Eigen::MatrixXd::Zero(S.q, nlocal);
  d_lambda_row_k.leftCols(nload_k) = PAR.lambda_jacobian[k].leftCols(nload_k);
  d_lambda_row_l.middleCols(nload_k, nload_l) = PAR.lambda_jacobian[l].leftCols(nload_l);
  d_lambda_row_k.middleCols(first_beta, S.nreg) = PAR.lambda_jacobian[k].rightCols(S.nreg);
  d_lambda_row_l.middleCols(first_beta, S.nreg) = PAR.lambda_jacobian[l].rightCols(S.nreg);
  d_cov = row_product_gradient(PAR, first_corr, d_lambda_row_k, d_lambda_row_l, row_k, row_l, chol_row_k, chol_row_l);
  if (rescov_index >= 0) d_cov(nlocal - 1) = 1.0;
  if (standardised) return;

  // append a parameter, return its local position
  auto add = [&](const int i) {
    if (i < 0) return -1;
    theta_index.push_back(i);
    return nlocal++;
  };
  // intercepts, latent means, scales, gamma and kappa
  const int nu_pos_k = add(S.nu_index[k]), nu_pos_l = add(S.nu_index[l]);
  first_alpha = nlocal;
  for (int a = 0; a < S.nmean; a++) add(S.first.alpha + a);
  scale_pos_k = add(S.scale_index[k]);
  scale_pos_l = add(S.scale_index[l]);
  first_gamma = nlocal;
  for (int a = 0; a < S.ngam; a++) add(S.first.gamma + a);
  const int first_kappa_k = nlocal;
  for (const int i : S.kappa_index[k]) add(i);
  const int first_kappa_l = nlocal;
  for (const int i : S.kappa_index[l]) add(i);

  // pad to the local length
  auto pad = [&](const Eigen::VectorXd &V) {
    Eigen::VectorXd o = Eigen::VectorXd::Zero(nlocal);
    o.head(V.size()) = V;
    return o;
  };
  // mean gradients
  d_cov_full = pad(d_cov);
  d_mu_k = pad(d_lambda_row_k.transpose() * PAR.alpha);
  d_mu_l = pad(d_lambda_row_l.transpose() * PAR.alpha);
  if (nu_pos_k >= 0) d_mu_k(nu_pos_k) = 1.0;
  if (nu_pos_l >= 0) d_mu_l(nu_pos_l) = 1.0;
  for (int a = 0; a < S.nmean; a++) {
    d_mu_k(first_alpha + a) = PAR.lambda_ib_inv(k, S.alpha_factor[a]);
    d_mu_l(first_alpha + a) = PAR.lambda_ib_inv(l, S.alpha_factor[a]);
  }

  // variance and scale gradients of one item
  auto build_scale_grad = [&](const int item, const Eigen::MatrixXd &d_lam, const Eigen::VectorXd &row,
                              const Eigen::VectorXd &chol_row, const int scale_pos,
                              Eigen::VectorXd &d_var_out, Eigen::VectorXd &d_scale_out) {
    d_scale_out = Eigen::VectorXd::Zero(nlocal);
    if (S.rsd[item]) {
      d_var_out = pad(row_product_gradient(PAR, first_corr, d_lam, d_lam, row, row, chol_row, chol_row));
      d_scale_out = d_var_out;
      if (scale_pos >= 0) d_scale_out(scale_pos) += 2.0 * PAR.residual_var(item);
      d_scale_out *= -0.5 * std::pow(PAR.scale(item), 3);
    } else if (scale_pos >= 0) {
      d_scale_out(scale_pos) = PAR.scale(item);
    }
  };
  build_scale_grad(k, d_lambda_row_k, row_k, chol_row_k, scale_pos_k, d_var_k, d_scale_k);
  build_scale_grad(l, d_lambda_row_l, row_l, chol_row_l, scale_pos_l, d_var_l, d_scale_l);

  // slope gradients
  d_pi_k = d_pi_l = Eigen::MatrixXd::Zero(nlocal, nx);
  d_pi_k.topRows(ncov_local) = d_lambda_row_k.transpose() * PAR.gamma;
  d_pi_l.topRows(ncov_local) = d_lambda_row_l.transpose() * PAR.gamma;
  for (int a = 0; a < S.ngam; a++) {
    d_pi_k(first_gamma + a, S.gamma_covariate[a]) = PAR.lambda_ib_inv(k, S.gamma_factor[a]);
    d_pi_l(first_gamma + a, S.gamma_covariate[a]) = PAR.lambda_ib_inv(l, S.gamma_factor[a]);
  }
  for (std::size_t a = 0; a < S.kappa_index[k].size(); a++) d_pi_k(first_kappa_k + a, S.kappa_covariate[k][a]) = 1.0;
  for (std::size_t a = 0; a < S.kappa_index[l].size(); a++) d_pi_l(first_kappa_l + a, S.kappa_covariate[l][a]) = 1.0;

  // Jacobian of the reduced form in the local parameters
  const double sk = PAR.scale(k), sl = PAR.scale(l);
  jacobian = Eigen::MatrixXd::Zero(nreduced, nthr + nlocal);
  for (int a = 0; a < cat_k - 1; a++) {
    jacobian(a, a) = sk;
    jacobian.row(a).tail(nlocal) = (-sk * d_mu_k + (PAR.tau(tau_offset_k + a) - PAR.mu(k)) * d_scale_k).transpose();
  }
  if (numeric_k) jacobian.row(0).tail(nlocal) = (-sk * d_mu_k - PAR.mu(k) * d_scale_k).transpose();
  for (int b = 0; b < cat_l - 1; b++) {
    jacobian(nloc_k + b, cat_k - 1 + b) = sl;
    jacobian.row(nloc_k + b).tail(nlocal) = (-sl * d_mu_l + (PAR.tau(tau_offset_l + b) - PAR.mu(l)) * d_scale_l).transpose();
  }
  if (numeric_l) jacobian.row(nloc_k).tail(nlocal) = (-sl * d_mu_l - PAR.mu(l) * d_scale_l).transpose();
  jacobian.row(nloc).tail(nlocal) = (sl * cov * d_scale_k + sk * cov * d_scale_l + sk * sl * d_cov_full).transpose();
  const int slope_row_k = nloc + 1, slope_row_l = slope_row_k + nslope_k;
  for (int a = 0; a < nx; a++) {
    jacobian.row(slope_row_k + a).tail(nlocal) = (sk * d_pi_k.col(a) + PAR.pi(k, a) * d_scale_k).transpose();
    jacobian.row(slope_row_l + a).tail(nlocal) = (sl * d_pi_l.col(a) + PAR.pi(l, a) * d_scale_l).transpose();
  }
  if (numeric_k) jacobian.row(slope_row_k + nx).tail(nlocal) = d_scale_k.transpose();
  if (numeric_l) jacobian.row(slope_row_l + nx).tail(nlocal) = d_scale_l.transpose();
}

std::vector<int> pairs::Pair::parameter_indices() const {
  std::vector<int> out;
  out.reserve(nthr + theta_index.size());
  for (int a = 0; a < cat_k - 1; a++) out.push_back(tau_offset_k + a);
  for (int a = 0; a < cat_l - 1; a++) out.push_back(tau_offset_l + a);
  out.insert(out.end(), theta_index.begin(), theta_index.end());
  return out;
}

void pairs::Pair::to_local_into(const Eigen::Ref<const Eigen::VectorXd> V, Eigen::VectorXd &OUTPUT) const {
  if (!standardised) {
    OUTPUT.noalias() = jacobian.transpose() * V;
    return;
  }
  OUTPUT.resize(nthr + nlocal);
  OUTPUT.head(nthr) = V.head(nthr);
  OUTPUT.tail(nlocal) = V(nthr) * d_cov;
}

Eigen::VectorXd pairs::Pair::to_local(const Eigen::Ref<const Eigen::VectorXd> V) const {
  Eigen::VectorXd out;
  to_local_into(V, out);
  return out;
}

void pairs::Pair::covariate_weights(const Eigen::Ref<const Eigen::VectorXd> X, const double YK, const double YL,
                                    Eigen::VectorXd &WK, Eigen::VectorXd &WL) const {
  WK.resize(nslope_k);
  WL.resize(nslope_l);
  WK.head(nx) = -X;
  WL.head(nx) = -X;
  if (numeric_k) WK(nx) = YK;
  if (numeric_l) WL(nx) = YL;
}

void pairs::Pair::add_score(const double N, const Eigen::Ref<const Eigen::VectorXd> G,
                            const Eigen::Ref<const Eigen::VectorXd> WK, const Eigen::Ref<const Eigen::VectorXd> WL,
                            Eigen::VectorXd &OUTPUT) const {
  const int first_slope = nloc + 1;
  OUTPUT.head(first_slope) += N * G;
  if (nslope_k > 0) OUTPUT.segment(first_slope, nslope_k) += N * G.head(nloc_k).sum() * WK;
  if (nslope_l > 0) OUTPUT.segment(first_slope + nslope_k, nslope_l) += N * G.segment(nloc_k, nloc_l).sum() * WL;
}

void pairs::Pair::add_info(const double N, const Eigen::Ref<const Eigen::MatrixXd> M,
                           const Eigen::Ref<const Eigen::VectorXd> WK, const Eigen::Ref<const Eigen::VectorXd> WL,
                           Eigen::MatrixXd &OUTPUT) const {
  const int first_slope = nloc + 1;
  OUTPUT.topLeftCorner(first_slope, first_slope) += N * M;
  if (nslope_k + nslope_l == 0) return;
  const Eigen::VectorXd u = M.leftCols(nloc_k).rowwise().sum();
  const Eigen::VectorXd v = M.middleCols(nloc_k, nloc_l).rowwise().sum();
  const double uu = u.head(nloc_k).sum(), uv = u.segment(nloc_k, nloc_l).sum(), vv = v.segment(nloc_k, nloc_l).sum();
  OUTPUT.block(0, first_slope, first_slope, nslope_k) += N * u * WK.transpose();
  OUTPUT.block(first_slope, 0, nslope_k, first_slope) += N * WK * u.transpose();
  OUTPUT.block(0, first_slope + nslope_k, first_slope, nslope_l) += N * v * WL.transpose();
  OUTPUT.block(first_slope + nslope_k, 0, nslope_l, first_slope) += N * WL * v.transpose();
  OUTPUT.block(first_slope, first_slope, nslope_k, nslope_k) += N * uu * WK * WK.transpose();
  OUTPUT.block(first_slope, first_slope + nslope_k, nslope_k, nslope_l) += N * uv * WK * WL.transpose();
  OUTPUT.block(first_slope + nslope_k, first_slope, nslope_l, nslope_k) += N * uv * WL * WK.transpose();
  OUTPUT.block(first_slope + nslope_k, first_slope + nslope_k, nslope_l, nslope_l) += N * vv * WL * WL.transpose();
}

void pairs::Pair::add_log_scale(const double N, const Eigen::Ref<const Eigen::VectorXd> SCALE,
                                Eigen::VectorXd &SCORE, Eigen::MatrixXd *INFO) const {
  const int row_k = nloc + 1 + nx, row_l = nloc + 1 + nslope_k + nx;
  if (numeric_k) {
    SCORE(row_k) += N / SCALE(k);
    if (INFO) (*INFO)(row_k, row_k) += N / (SCALE(k) * SCALE(k));
  }
  if (numeric_l) {
    SCORE(row_l) += N / SCALE(l);
    if (INFO) (*INFO)(row_l, row_l) += N / (SCALE(l) * SCALE(l));
  }
}

void pairs::Pair::unit_score(const Eigen::Ref<const Eigen::VectorXd> X, const double YK, const double YL,
                             const Eigen::Ref<const Eigen::VectorXd> SCALE, UnitWork &WORK,
                             Eigen::VectorXd &SCORE) const {
  SCORE.setZero();
  covariate_weights(X, YK, YL, WORK.weights_k, WORK.weights_l);
  add_score(1.0, WORK.score, WORK.weights_k, WORK.weights_l, SCORE);
  add_log_scale(1.0, SCALE, SCORE, nullptr);
}

// Add the regression terms of a row-product Hessian.
// @param PAR Model matrices.
// @param PAIR Pair.
// @param ITEM Item of the row.
// @param D Jacobian of the row.
// @param W Vector the row multiplies.
// @param HESSIAN Local Hessian.
static void beta_curvature(const model::Matrices &PAR, const pairs::Pair &PAIR, const int ITEM,
                           const Eigen::MatrixXd &D, const Eigen::VectorXd &W, Eigen::MatrixXd &HESSIAN) {
  const model::Structure &S = PAR.structure;
  const int nload = PAIR.first_corr, first_beta = PAIR.first_beta;
  const Eigen::VectorXd Aw = PAR.ib_inv * W;
  for (int b = 0; b < S.nreg; b++) {
    const int i = S.beta_row[b], j = S.beta_col[b];
    const Eigen::VectorXd col = Aw(j) * D.row(i).head(nload).transpose();
    HESSIAN.block(0, first_beta + b, nload, 1) += col;
    HESSIAN.block(first_beta + b, 0, 1, nload) += col.transpose();
    for (int c = 0; c < S.nreg; c++) {
      const int r = S.beta_row[c], t = S.beta_col[c];
      HESSIAN(first_beta + b, first_beta + c) +=
        PAR.lambda_ib_inv(ITEM, r) * PAR.ib_inv(t, i) * Aw(j) +
        PAR.lambda_ib_inv(ITEM, i) * PAR.ib_inv(j, r) * Aw(t);
    }
  }
}

// Hessian of row_a' Psi row_b in the local parameters.
// @param PAR Model matrices.
// @param PAIR Pair.
// @param D_A Jacobian of row a.
// @param D_B Jacobian of row b.
// @param ROW_A Row a.
// @param ROW_B Row b.
// @param CHOL_A Row a times the Cholesky factor.
// @param CHOL_B Row b times the Cholesky factor.
// @param D_PRODUCT Gradient of the product.
// @param ITEM_A Item of row a.
// @param ITEM_B Item of row b.
static Eigen::MatrixXd row_product_hessian(const model::Matrices &PAR, const pairs::Pair &PAIR,
                                           const Eigen::MatrixXd &D_A, const Eigen::MatrixXd &D_B,
                                           const Eigen::VectorXd &ROW_A, const Eigen::VectorXd &ROW_B,
                                           const Eigen::VectorXd &CHOL_A, const Eigen::VectorXd &CHOL_B,
                                           const Eigen::Ref<const Eigen::VectorXd> D_PRODUCT,
                                           const int ITEM_A, const int ITEM_B) {
  const model::Structure &S = PAR.structure;
  const int q = S.q, first_corr = PAIR.first_corr, ncorr = S.ncorr, nvar = S.nvar;

  // direct Psi
  if (S.latcov == model::LatCov::direct) {
    const Eigen::MatrixXd cross = D_A.transpose() * PAR.psi * D_B;
    Eigen::MatrixXd hessian = cross + cross.transpose();
    for (int a = 0; a < ncorr; a++) {
      Eigen::VectorXd ea = Eigen::VectorXd::Zero(q), eb = Eigen::VectorXd::Zero(q);
      ea(S.corr_row[a]) += ROW_B(S.corr_col[a]);
      ea(S.corr_col[a]) += ROW_B(S.corr_row[a]);
      eb(S.corr_row[a]) += ROW_A(S.corr_col[a]);
      eb(S.corr_col[a]) += ROW_A(S.corr_row[a]);
      const Eigen::VectorXd col = D_A.transpose() * ea + D_B.transpose() * eb;
      hessian.col(first_corr + a) += col;
      hessian.row(first_corr + a) += col.transpose();
    }
    for (int v = 0; v < nvar; v++) {
      const int h = S.logsd_factor[v], pos = first_corr + ncorr + v;
      const double w = 2.0 * PAR.sd(h) * PAR.sd(h);
      const Eigen::VectorXd col = w * (D_A.row(h).transpose() * ROW_B(h) + D_B.row(h).transpose() * ROW_A(h));
      hessian.col(pos) += col;
      hessian.row(pos) += col.transpose();
      hessian(pos, pos) += 2.0 * w * ROW_A(h) * ROW_B(h);
    }
    if (S.nreg > 0) {
      beta_curvature(PAR, PAIR, ITEM_A, D_A, PAR.psi * ROW_B, hessian);
      beta_curvature(PAR, PAIR, ITEM_B, D_B, PAR.psi * ROW_A, hessian);
    }
    return hessian;
  }

  // lkj Cholesky, first derivatives of both rows times the factor
  const Eigen::MatrixXd sd_d_a = PAR.sd.asDiagonal() * D_A, sd_d_b = PAR.sd.asDiagonal() * D_B;
  Eigen::MatrixXd d_chol_a = PAR.chol * sd_d_a, d_chol_b = PAR.chol * sd_d_b;
  for (int a = 0; a < ncorr; a++) {
    d_chol_a.col(first_corr + a) = ROW_A(S.corr_col[a]) * PAR.dchol.col(a);
    d_chol_b.col(first_corr + a) = ROW_B(S.corr_col[a]) * PAR.dchol.col(a);
  }
  for (int v = 0; v < nvar; v++) {
    d_chol_a.col(first_corr + ncorr + v) = ROW_A(S.logsd_factor[v]) * PAR.chol.col(S.logsd_factor[v]);
    d_chol_b.col(first_corr + ncorr + v) = ROW_B(S.logsd_factor[v]) * PAR.chol.col(S.logsd_factor[v]);
  }
  // cross products of first derivatives
  Eigen::MatrixXd hessian = d_chol_a.transpose() * d_chol_b;
  hessian += hessian.transpose().eval();

  // loading terms mixed with correlations and log sds
  const Eigen::VectorXd dchol_b = PAR.dchol.transpose() * CHOL_B, dchol_a = PAR.dchol.transpose() * CHOL_A;
  const Eigen::VectorXd cholt_b = PAR.chol.transpose() * CHOL_B, cholt_a = PAR.chol.transpose() * CHOL_A;
  for (int a = 0; a < ncorr; a++) {
    const Eigen::VectorXd v = sd_d_a.row(S.corr_col[a]).transpose() * dchol_b(a) +
                              sd_d_b.row(S.corr_col[a]).transpose() * dchol_a(a);
    hessian.col(first_corr + a) += v;
    hessian.row(first_corr + a) += v.transpose();
  }
  for (int s = 0; s < nvar; s++) {
    const int h = S.logsd_factor[s];
    const Eigen::VectorXd v = sd_d_a.row(h).transpose() * cholt_b(h) + sd_d_b.row(h).transpose() * cholt_a(h);
    hessian.col(first_corr + ncorr + s) += v;
    hessian.row(first_corr + ncorr + s) += v.transpose();
  }
  // second derivatives of the Cholesky factor in the correlations
  for (int a = 0; a < ncorr; a++) {
    for (int b = a; b < ncorr && S.corr_col[b] == S.corr_col[a]; b++) {
      const int c = S.corr_col[a], i0 = S.corr_row[a], i1 = S.corr_row[b];
      Eigen::VectorXd d2_chol = Eigen::VectorXd::Zero(q);
      if (i0 < i1) {
        d2_chol(i1) = -PAR.lkj_cumw(i1, c) * PAR.lkj_z(i0, c) * PAR.lkj_w(i1, c) * PAR.lkj_w(i1, c);
        for (int i = i1 + 1; i <= c; i++) d2_chol(i) = PAR.chol(i, c) * PAR.lkj_z(i0, c) * PAR.lkj_z(i1, c);
      } else {
        d2_chol(i0) = -2.0 * PAR.lkj_cumw(i0, c) * PAR.lkj_z(i0, c) * PAR.lkj_w(i0, c) * PAR.lkj_w(i0, c);
        for (int i = i0 + 1; i <= c; i++) d2_chol(i) = PAR.chol(i, c) * (2.0 * PAR.lkj_z(i0, c) * PAR.lkj_z(i0, c) - 1.0);
      }
      const double v = ROW_A(c) * d2_chol.dot(CHOL_B) + ROW_B(c) * d2_chol.dot(CHOL_A);
      hessian(first_corr + a, first_corr + b) += v;
      if (b != a) hessian(first_corr + b, first_corr + a) += v;
    }
  }
  // log sd terms
  for (int s = 0; s < nvar; s++) {
    const int pos = first_corr + ncorr + s;
    hessian(pos, pos) += D_PRODUCT(pos);
    for (int a = 0; a < ncorr; a++) {
      if (S.corr_col[a] != S.logsd_factor[s]) continue;
      hessian(first_corr + a, pos) += D_PRODUCT(first_corr + a);
      hessian(pos, first_corr + a) += D_PRODUCT(first_corr + a);
    }
  }
  if (S.nreg > 0) {
    beta_curvature(PAR, PAIR, ITEM_A, D_A, PAR.sd.cwiseProduct(cholt_b), hessian);
    beta_curvature(PAR, PAIR, ITEM_B, D_B, PAR.sd.cwiseProduct(cholt_a), hessian);
  }
  return hessian;
}

Eigen::MatrixXd pairs::cov_hessian(const model::Matrices &PAR, const Pair &PAIR) {
  return row_product_hessian(PAR, PAIR, PAIR.d_lambda_row_k, PAIR.d_lambda_row_l, PAIR.row_k, PAIR.row_l,
                             PAIR.chol_row_k, PAIR.chol_row_l, PAIR.d_cov, PAIR.k, PAIR.l);
}

Eigen::MatrixXd pairs::reduced_curvature(const model::Matrices &PAR, const Pair &PAIR,
                                         const Eigen::Ref<const Eigen::VectorXd> SCORE) {
  const model::Structure &S = PAR.structure;
  const int nthr = PAIR.nthr, nlocal = PAIR.nlocal, ncov_local = PAIR.ncov_local;
  const double score_rho = SCORE(PAIR.nloc);
  // Hessian of one item's mean
  auto mu_hessian = [&](const int ITEM, const Eigen::MatrixXd &D, const double A, const Eigen::VectorXd &WX) {
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(nlocal, nlocal);
    Eigen::MatrixXd h0 = Eigen::MatrixXd::Zero(ncov_local, ncov_local);
    const Eigen::VectorXd w = A * PAR.alpha + PAR.gamma * WX;
    beta_curvature(PAR, PAIR, ITEM, D, w, h0);
    H.topLeftCorner(ncov_local, ncov_local) = h0;
    for (int a = 0; a < S.nmean; a++) {
      const Eigen::VectorXd col = A * D.row(S.alpha_factor[a]).transpose();
      H.block(0, PAIR.first_alpha + a, ncov_local, 1) += col;
      H.block(PAIR.first_alpha + a, 0, 1, ncov_local) += col.transpose();
    }
    for (int a = 0; a < S.ngam; a++) {
      const Eigen::VectorXd col = WX(S.gamma_covariate[a]) * D.row(S.gamma_factor[a]).transpose();
      H.block(0, PAIR.first_gamma + a, ncov_local, 1) += col;
      H.block(PAIR.first_gamma + a, 0, 1, ncov_local) += col.transpose();
    }
    return H;
  };
  // Hessian of one item's scale
  auto scale_hessian = [&](const int ITEM, const Eigen::MatrixXd &D, const Eigen::VectorXd &ROW,
                           const Eigen::VectorXd &CHOL_ROW, const Eigen::VectorXd &D_VAR, const int SCALE_POS) {
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(nlocal, nlocal);
    const double sc = PAR.scale(ITEM);
    if (!S.rsd[ITEM]) {
      if (SCALE_POS >= 0) H(SCALE_POS, SCALE_POS) = sc;
      return H;
    }
    Eigen::VectorXd gt = D_VAR;
    H.topLeftCorner(ncov_local, ncov_local) = row_product_hessian(
      PAR, PAIR, D, D, ROW, ROW, CHOL_ROW, CHOL_ROW, D_VAR.head(ncov_local), ITEM, ITEM);
    if (SCALE_POS >= 0) {
      gt(SCALE_POS) += 2.0 * PAR.residual_var(ITEM);
      H(SCALE_POS, SCALE_POS) += 4.0 * PAR.residual_var(ITEM);
    }
    return Eigen::MatrixXd(0.75 * std::pow(sc, 5) * gt * gt.transpose() - 0.5 * std::pow(sc, 3) * H);
  };

  const Eigen::MatrixXd H_scale_k = scale_hessian(PAIR.k, PAIR.d_lambda_row_k, PAIR.row_k, PAIR.chol_row_k, PAIR.d_var_k, PAIR.scale_pos_k);
  const Eigen::MatrixXd H_scale_l = scale_hessian(PAIR.l, PAIR.d_lambda_row_l, PAIR.row_l, PAIR.chol_row_l, PAIR.d_var_l, PAIR.scale_pos_l);
  Eigen::MatrixXd W = Eigen::MatrixXd::Zero(nthr + nlocal, nthr + nlocal);
  // threshold, mean, slope and scale terms of one item
  auto add_item_terms = [&](const int ITEM, const int TAU_OFFSET, const int CAT, const int FIRST_LOC, const int NLOC,
                            const int FIRST_THR, const int FIRST_SLOPE, const bool NUMERIC, const Eigen::MatrixXd &D_LAMBDA_ROW,
                            const Eigen::VectorXd &D_MU, const Eigen::MatrixXd &D_PI, const Eigen::VectorXd &D_SCALE,
                            const Eigen::MatrixXd &H_SCALE) {
    const Eigen::VectorXd score_loc = SCORE.segment(FIRST_LOC, NLOC), score_slope = SCORE.segment(FIRST_SLOPE, S.nx);
    const double sum_loc = score_loc.sum();
    double weight_scale = PAR.pi.row(ITEM).dot(score_slope);
    if (NUMERIC) {
      weight_scale += -PAR.mu(ITEM) * score_loc(0) + SCORE(FIRST_SLOPE + S.nx);
    } else {
      weight_scale += score_loc.dot((PAR.tau.segment(TAU_OFFSET, CAT - 1).array() - PAR.mu(ITEM)).matrix());
    }
    Eigen::VectorXd e = Eigen::VectorXd::Zero(nthr + nlocal), g = Eigen::VectorXd::Zero(nthr + nlocal);
    if (!NUMERIC) e.segment(FIRST_THR, CAT - 1) = score_loc;
    e.tail(nlocal) = -sum_loc * D_MU + D_PI * score_slope;
    g.tail(nlocal) = D_SCALE;
    W += g * e.transpose() + e * g.transpose();
    W.bottomRightCorner(nlocal, nlocal) += weight_scale * H_SCALE +
      PAR.scale(ITEM) * mu_hessian(ITEM, D_LAMBDA_ROW, -sum_loc, score_slope);
  };
  add_item_terms(PAIR.k, PAIR.tau_offset_k, PAIR.cat_k, 0, PAIR.nloc_k, 0, PAIR.nloc + 1, PAIR.numeric_k,
                 PAIR.d_lambda_row_k, PAIR.d_mu_k, PAIR.d_pi_k, PAIR.d_scale_k, H_scale_k);
  add_item_terms(PAIR.l, PAIR.tau_offset_l, PAIR.cat_l, PAIR.nloc_k, PAIR.nloc_l, PAIR.cat_k - 1,
                 PAIR.nloc + 1 + PAIR.nslope_k, PAIR.numeric_l, PAIR.d_lambda_row_l, PAIR.d_mu_l, PAIR.d_pi_l,
                 PAIR.d_scale_l, H_scale_l);
  // correlation terms
  if (score_rho != 0.0) {
    const double sk = PAR.scale(PAIR.k), sl = PAR.scale(PAIR.l), c = PAIR.cov;
    const Eigen::VectorXd &gk = PAIR.d_scale_k, &gl = PAIR.d_scale_l, &gc = PAIR.d_cov_full;
    Eigen::MatrixXd R = c * (gk * gl.transpose()) + sl * (gk * gc.transpose()) + sk * (gl * gc.transpose());
    R += R.transpose().eval();
    R += c * sl * H_scale_k + c * sk * H_scale_l;
    R.topLeftCorner(ncov_local, ncov_local) += sk * sl * cov_hessian(PAR, PAIR);
    W.bottomRightCorner(nlocal, nlocal) += score_rho * R;
  }
  return W;
}

double pairs::unit_loglik(const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR, Grid *GRID,
                          const int UNIT, const Order ORDER, UnitWork &WORK) {
  const Reduced &R = REDUCED;
  UnitWork &W = WORK;
  const int k = PAIR.k, l = PAIR.l, t = static_cast<int>(DATA.stratum(UNIT));
  const double yk = DATA.responses(UNIT, k), yl = DATA.responses(UNIT, l);
  const double shift_k = R.shift(DATA.strata.col(t), k), shift_l = R.shift(DATA.strata.col(t), l);

  // ordinal pair, from the grid cell
  if (!PAIR.numeric_k && !PAIR.numeric_l) {
    const int sk = static_cast<int>(yk), sl = static_cast<int>(yl);
    GRID->fill(R.tau, PAIR.tau_offset_k, PAIR.tau_offset_l, shift_k, shift_l,
               std::max(sk, 1), sk + 1, std::max(sl, 1), sl + 1);
    const double pe = GRID->cell_probability(sk, sl, W.cell_score, W.cell_hessian);
    if (ORDER != Order::value) W.score = W.cell_score / pe;
    if (ORDER == Order::hessian) {
      W.info.noalias() = W.cell_score * W.cell_score.transpose() / (pe * pe);
      W.info -= W.cell_hessian / pe;
    }
    return std::log(pe);
  }

  const double rho = PAIR.rho, r2 = 1.0 - rho * rho, r = std::sqrt(r2), log2pi = std::log(2.0 * M_PI);
  // numeric pair, bivariate normal density
  if (PAIR.numeric_k && PAIR.numeric_l) {
    const double zk = R.scale(k) * yk + R.location(k) - shift_k;
    const double zl = R.scale(l) * yl + R.location(l) - shift_l;
    const double q = zk * zk - 2.0 * rho * zk * zl + zl * zl, r4 = r2 * r2;
    if (ORDER != Order::value) {
      W.score.resize(3);
      W.score << -(zk - rho * zl) / r2, -(zl - rho * zk) / r2, (rho + zk * zl) / r2 - rho * q / r4;
    }
    if (ORDER == Order::hessian) {
      W.info.resize(3, 3);
      W.info(0, 0) = W.info(1, 1) = 1.0 / r2;
      W.info(0, 1) = W.info(1, 0) = -rho / r2;
      W.info(0, 2) = W.info(2, 0) = -zl / r2 + 2.0 * rho * (zk - rho * zl) / r4;
      W.info(1, 2) = W.info(2, 1) = -zk / r2 + 2.0 * rho * (zl - rho * zk) / r4;
      W.info(2, 2) = -((1.0 + rho * rho) / r4 + 4.0 * rho * zk * zl / r4 - q / r4 - 4.0 * rho * rho * q / (r4 * r2));
    }
    return -log2pi - 0.5 * std::log(r2) - 0.5 * q / r2 + std::log(R.scale(k)) + std::log(R.scale(l));
  }

  // mixed pair, numeric density times conditional category probability
  const int numeric_item = PAIR.numeric_k ? k : l;
  const int cat = PAIR.numeric_k ? PAIR.cat_l : PAIR.cat_k;
  const int tau_offset = PAIR.numeric_k ? PAIR.tau_offset_l : PAIR.tau_offset_k;
  const int category = static_cast<int>(PAIR.numeric_k ? yl : yk);
  const double z = R.scale(numeric_item) * (PAIR.numeric_k ? yk : yl) + R.location(numeric_item) -
                   (PAIR.numeric_k ? shift_k : shift_l);
  const double shift_other = PAIR.numeric_k ? shift_l : shift_k;
  const bool top = category == cat - 1, bot = category == 0;
  const double hi = top ? 0.0 : R.tau(tau_offset + category) - shift_other;
  const double lo = bot ? 0.0 : R.tau(tau_offset + category - 1) - shift_other;
  const double uh = (hi - rho * z) / r, ul = (lo - rho * z) / r;
  const double ph = top ? 0.0 : binorm::normal_pdf(uh);
  const double pl = bot ? 0.0 : binorm::normal_pdf(ul);
  const double raw_pr = (top ? 1.0 : binorm::normal_cdf(uh)) - (bot ? 0.0 : binorm::normal_cdf(ul));
  const double pr = std::max(raw_pr, MIN_CELL_PROB);
  const double r3 = r2 * r;
  // derivatives of the two standardised bounds in z, the thresholds and rho
  Eigen::Vector4d du, dl;
  du << -rho / r, 0.0, 1.0 / r, (rho * hi - z) / r3;
  dl << -rho / r, 1.0 / r, 0.0, (rho * lo - z) / r3;
  const Eigen::Vector4d dd = ph * du - pl * dl;
  const int first_thr = PAIR.numeric_k ? 1 : 0, pos_z = PAIR.numeric_k ? 0 : PAIR.nloc_k;
  const int pos[4] = {pos_z, bot ? -1 : first_thr + category - 1, top ? -1 : first_thr + category, PAIR.nloc};
  if (ORDER != Order::value) {
    W.score.setZero(PAIR.nloc + 1);
    for (int a = 0; a < 4; a++) if (pos[a] >= 0) W.score(pos[a]) += dd(a) / pr;
    W.score(pos_z) -= z;
  }
  if (ORDER == Order::hessian) {
    Eigen::Matrix4d H = Eigen::Matrix4d::Zero();
    if (!top) {
      H += -ph * uh * du * du.transpose();
      H(0, 3) += -ph / r3;
      H(3, 0) += -ph / r3;
      H(2, 3) += ph * rho / r3;
      H(3, 2) += ph * rho / r3;
      H(3, 3) += ph * (hi / r3 + 3.0 * rho * (rho * hi - z) / (r3 * r2));
    }
    if (!bot) {
      H += pl * ul * dl * dl.transpose();
      H(0, 3) += pl / r3;
      H(3, 0) += pl / r3;
      H(1, 3) += -pl * rho / r3;
      H(3, 1) += -pl * rho / r3;
      H(3, 3) += -pl * (lo / r3 + 3.0 * rho * (rho * lo - z) / (r3 * r2));
    }
    const Eigen::Matrix4d M4 = dd * dd.transpose() / (pr * pr) - H / pr;
    W.info.setZero(PAIR.nloc + 1, PAIR.nloc + 1);
    for (int a = 0; a < 4; a++) {
      for (int b = 0; b < 4; b++) if (pos[a] >= 0 && pos[b] >= 0) W.info(pos[a], pos[b]) += M4(a, b);
    }
    W.info(pos_z, pos_z) += 1.0;
  }
  return -0.5 * log2pi - 0.5 * z * z + std::log(R.scale(numeric_item)) + std::log(pr);
}

void pairs::pair_loglik(const model::Items &ITEMS, const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR,
                        const Order ORDER, double &LL, Eigen::VectorXd &SCORE, Eigen::MatrixXd &INFO,
                        Eigen::MatrixXd *CELL_SCORES, Eigen::MatrixXd *PATTERN_SCORES) {
  const int nscore = PAIR.nloc + 1, ncells = PAIR.cat_k * PAIR.cat_l;
  const bool derivatives = ORDER != Order::value, hessian = ORDER == Order::hessian;
  const bool ordinal_pair = !PAIR.numeric_k && !PAIR.numeric_l;
  UnitWork W;

  // ordinal pair from tables, by stratum
  if (DATA.tables && ordinal_pair) {
    Grid grid(PAIR.cat_k, PAIR.cat_l, PAIR.rho, ORDER);
    Eigen::VectorXd g, score_t(derivatives ? nscore : 0), cell_full(CELL_SCORES ? PAIR.nreduced : 0), cell_local;
    Eigen::MatrixXd cell_hessian, info_t(hessian ? nscore : 0, hessian ? nscore : 0);
    for (int t = 0; t < DATA.strata.cols(); t++) {
      const double shift_k = REDUCED.shift(DATA.strata.col(t), PAIR.k);
      const double shift_l = REDUCED.shift(DATA.strata.col(t), PAIR.l);
      grid.fill(REDUCED.tau, PAIR.tau_offset_k, PAIR.tau_offset_l, shift_k, shift_l, 1, PAIR.cat_k, 1, PAIR.cat_l);
      PAIR.covariate_weights(DATA.strata.col(t), 0.0, 0.0, W.weights_k, W.weights_l);
      const int o = t * ITEMS.ncell + PAIR.cell_offset;
      if (derivatives) score_t.setZero();
      if (hessian) info_t.setZero();
      for (int sk = 0; sk < PAIR.cat_k; sk++) {
        for (int sl = 0; sl < PAIR.cat_l; sl++) {
          const int c = sk * PAIR.cat_l + sl;
          const double n = DATA.freq(o + c);
          if (n == 0.0 && !CELL_SCORES && !PATTERN_SCORES) continue;
          const double pe = grid.cell_probability(sk, sl, g, cell_hessian);
          if (PATTERN_SCORES) {
            PATTERN_SCORES->col(o + c).head(PAIR.nthr + 1) = g / pe;
          }
          if (CELL_SCORES) {
            cell_full.setZero();
            PAIR.add_score(1.0 / pe, g, W.weights_k, W.weights_l, cell_full);
            PAIR.to_local_into(cell_full, cell_local);
            CELL_SCORES->col(t * ncells + c) = cell_local;
          }
          if (n == 0.0) continue;
          LL += n * std::log(pe);
          if (derivatives) score_t += (n / pe) * g;
          if (hessian) info_t += n * (g * g.transpose() / (pe * pe) - cell_hessian / pe);
        }
      }
      if (derivatives) PAIR.add_score(1.0, score_t, W.weights_k, W.weights_l, SCORE);
      if (hessian) PAIR.add_info(1.0, info_t, W.weights_k, W.weights_l, INFO);
    }
    return;
  }

  // unit rows
  std::unique_ptr<Grid> grid;
  if (ordinal_pair) grid.reset(new Grid(PAIR.cat_k, PAIR.cat_l, PAIR.rho, ORDER));
  for (int u = 0; u < DATA.responses.rows(); u++) {
    const double yk = DATA.responses(u, PAIR.k), yl = DATA.responses(u, PAIR.l);
    if (std::isnan(yk) || std::isnan(yl)) continue;
    const double n = DATA.weights(u);
    LL += n * unit_loglik(REDUCED, DATA, PAIR, grid.get(), u, ORDER, W);
    if (!derivatives) continue;
    PAIR.covariate_weights(DATA.strata.col(static_cast<int>(DATA.stratum(u))), yk, yl, W.weights_k, W.weights_l);
    PAIR.add_score(n, W.score, W.weights_k, W.weights_l, SCORE);
    if (hessian) PAIR.add_info(n, W.info, W.weights_k, W.weights_l, INFO);
    PAIR.add_log_scale(n, REDUCED.scale, SCORE, hessian ? &INFO : nullptr);
  }
}

// Total weight of the units observed on both items.
// @param DATA Group data.
// @param K Item k.
// @param L Item l.
static double valid_pair_weight(const pairs::GroupData &DATA, const int K, const int L) {
  if (!DATA.has_missing) return DATA.total_weight;
  double total = 0.0;
  for (int u = 0; u < DATA.responses.rows(); u++) {
    if (!std::isnan(DATA.responses(u, K)) && !std::isnan(DATA.responses(u, L))) {
      total += DATA.weights(u);
    }
  }
  return total;
}

// Add the Fisher information of a pair of numeric items.
// @param REDUCED Reduced form.
// @param DATA Group data.
// @param PAIR Pair.
// @param FISHER Reduced-form information.
static void add_continuous_pair_fisher(const pairs::Reduced &REDUCED, const pairs::GroupData &DATA,
                                       const pairs::Pair &PAIR, Eigen::MatrixXd &FISHER) {
  const double rho = PAIR.rho;
  const double r2 = 1.0 - rho * rho;
  const double r4 = r2 * r2;
  const double sk = REDUCED.scale(PAIR.k);
  const double sl = REDUCED.scale(PAIR.l);
  const int nx = DATA.strata.rows();

  // information in the two locations
  Eigen::Matrix3d info_loc = Eigen::Matrix3d::Zero();
  info_loc(0, 0) = 1.0 / r2;
  info_loc(1, 1) = 1.0 / r2;
  info_loc(0, 1) = -rho / r2;
  info_loc(1, 0) = -rho / r2;

  // slope and log-scale weights by stratum
  Eigen::VectorXd wk(PAIR.nslope_k), wl(PAIR.nslope_l);
  double pair_weight = 0.0;

  if (nx == 0) {
    pair_weight = valid_pair_weight(DATA, PAIR.k, PAIR.l);
    if (pair_weight <= 0.0) return;
    wk(0) = -REDUCED.location(PAIR.k) / sk;
    wl(0) = -REDUCED.location(PAIR.l) / sl;
    PAIR.add_info(pair_weight, info_loc, wk, wl, FISHER);
  } else {
    Eigen::VectorXd stratum_weight = Eigen::VectorXd::Zero(DATA.strata.cols());
    for (int u = 0; u < DATA.responses.rows(); u++) {
      if (std::isnan(DATA.responses(u, PAIR.k)) || std::isnan(DATA.responses(u, PAIR.l))) continue;
      stratum_weight(static_cast<int>(DATA.stratum(u))) += DATA.weights(u);
    }
    for (int t = 0; t < DATA.strata.cols(); t++) {
      const double wt = stratum_weight(t);
      if (wt <= 0.0) continue;
      const Eigen::VectorXd x = DATA.strata.col(t);
      const double shift_k = REDUCED.shift(x, PAIR.k), shift_l = REDUCED.shift(x, PAIR.l);
      wk.head(nx) = -x;
      wl.head(nx) = -x;
      wk(nx) = -(REDUCED.location(PAIR.k) - shift_k) / sk;
      wl(nx) = -(REDUCED.location(PAIR.l) - shift_l) / sl;
      PAIR.add_info(wt, info_loc, wk, wl, FISHER);
      pair_weight += wt;
    }
    if (pair_weight <= 0.0) return;
  }

  // rho and log-scale terms
  const int row_k = PAIR.nloc + 1 + nx;
  const int row_l = PAIR.nloc + 1 + PAIR.nslope_k + nx;
  const double info_rk = pair_weight * (rho / r2) / sk;
  const double info_rl = pair_weight * (rho / r2) / sl;
  const double info_kl = pair_weight * (-rho * rho / r2) / (sk * sl);

  FISHER(2, 2) += pair_weight * (1.0 + rho * rho) / r4;
  FISHER(2, row_k) += info_rk;
  FISHER(row_k, 2) += info_rk;
  FISHER(2, row_l) += info_rl;
  FISHER(row_l, 2) += info_rl;
  FISHER(row_k, row_k) += pair_weight * ((2.0 - rho * rho) / r2) / (sk * sk);
  FISHER(row_l, row_l) += pair_weight * ((2.0 - rho * rho) / r2) / (sl * sl);
  FISHER(row_k, row_l) += info_kl;
  FISHER(row_l, row_k) += info_kl;
}

void pairs::pair_fisher(const model::Items &ITEMS, const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR,
                        Eigen::MatrixXd &FISHER) {
  if (PAIR.numeric_k && PAIR.numeric_l) {
    add_continuous_pair_fisher(REDUCED, DATA, PAIR, FISHER);
    return;
  }
  const int nscore = PAIR.nloc + 1;
  const bool ordinal_pair = !PAIR.numeric_k && !PAIR.numeric_l;
  UnitWork W;

  // ordinal pair from tables, expected cell frequencies by stratum
  if (DATA.tables && ordinal_pair) {
    Grid grid(PAIR.cat_k, PAIR.cat_l, PAIR.rho, Order::gradient);
    Eigen::VectorXd cell_grad;
    Eigen::MatrixXd empty_hessian, info_stratum(nscore, nscore);
    for (int t = 0; t < DATA.strata.cols(); t++) {
      const int offset = t * ITEMS.ncell + PAIR.cell_offset;
      const int ncells = PAIR.cat_k * PAIR.cat_l;
      const double stratum_weight = DATA.freq.segment(offset, ncells).sum();
      if (stratum_weight <= 0.0) continue;

      const double shift_k = REDUCED.shift(DATA.strata.col(t), PAIR.k);
      const double shift_l = REDUCED.shift(DATA.strata.col(t), PAIR.l);
      grid.fill(REDUCED.tau, PAIR.tau_offset_k, PAIR.tau_offset_l, shift_k, shift_l, 1, PAIR.cat_k, 1, PAIR.cat_l);
      PAIR.covariate_weights(DATA.strata.col(t), 0.0, 0.0, W.weights_k, W.weights_l);

      info_stratum.setZero();
      for (int sk = 0; sk < PAIR.cat_k; sk++) {
        for (int sl = 0; sl < PAIR.cat_l; sl++) {
          const double pe = grid.cell_probability(sk, sl, cell_grad, empty_hessian);
          info_stratum.noalias() += (stratum_weight / pe) * (cell_grad * cell_grad.transpose());
        }
      }
      PAIR.add_info(1.0, info_stratum, W.weights_k, W.weights_l, FISHER);
    }
    return;
  }

  // unit rows, outer product of unit scores
  std::unique_ptr<Grid> grid;
  if (ordinal_pair) grid.reset(new Grid(PAIR.cat_k, PAIR.cat_l, PAIR.rho, Order::gradient));
  Eigen::VectorXd score(PAIR.nreduced);
  for (int u = 0; u < DATA.responses.rows(); u++) {
    const double yk = DATA.responses(u, PAIR.k), yl = DATA.responses(u, PAIR.l);
    if (std::isnan(yk) || std::isnan(yl)) continue;
    const double weight = DATA.weights(u);
    unit_loglik(REDUCED, DATA, PAIR, grid.get(), u, Order::gradient, W);
    PAIR.unit_score(DATA.strata.col(static_cast<int>(DATA.stratum(u))), yk, yl, REDUCED.scale, W, score);
    FISHER.noalias() += weight * (score * score.transpose());
  }
}

void pairs::univariate_margins(const Eigen::Ref<const Eigen::VectorXd> TAU, const model::Items &ITEMS,
                               const Eigen::Ref<const Eigen::VectorXd> UFREQ, const Order ORDER, double &LL,
                               Eigen::VectorXd &GRADIENT, Eigen::MatrixXd &HESSIAN, Eigen::MatrixXd &SCORES,
                               const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS) {
  if (UFREQ.size() == 0) return;
  for (int k = 0, uk = 0; k < ITEMS.p; uk += ITEMS.cat(k), k++) {
    const int ck = ITEMS.cat(k), tk = ITEMS.tau_offset(k);
    const double wk = ITEM_WEIGHTS.size() > 0 ? ITEM_WEIGHTS(k) : 1.0;
    if (wk == 0.0) continue;
    for (int a = 0; a < ck; a++) {
      const double nc = wk * UFREQ(uk + a);
      if (nc == 0.0) continue;
      const bool up = a < ck - 1, dw = a > 0;
      const double hi = up ? TAU(tk + a) : 0.0, lo = dw ? TAU(tk + a - 1) : 0.0;
      const double raw_pe = (up ? binorm::normal_cdf(hi) : 1.0) - (dw ? binorm::normal_cdf(lo) : 0.0);
      const double pe = std::max(raw_pe, MIN_CELL_PROB);
      LL += nc * std::log(pe);
      if (ORDER == Order::value) continue;

      // derivatives in the two thresholds
      const double ghi = up ? binorm::normal_pdf(hi) : 0.0;
      const double glo = dw ? -binorm::normal_pdf(lo) : 0.0;
      if (up) GRADIENT(tk + a) += nc * ghi / pe;
      if (dw) GRADIENT(tk + a - 1) += nc * glo / pe;
      if (SCORES.size() > 0) {
        if (up) SCORES(tk + a, uk + a) = ghi / pe;
        if (dw) SCORES(tk + a - 1, uk + a) = glo / pe;
      }
      if (ORDER == Order::hessian) {
        if (up) HESSIAN(tk + a, tk + a) += nc * (ghi * ghi / (pe * pe) + hi * ghi / pe);
        if (dw) HESSIAN(tk + a - 1, tk + a - 1) += nc * (glo * glo / (pe * pe) + lo * glo / pe);
        if (up && dw) {
          HESSIAN(tk + a, tk + a - 1) += nc * ghi * glo / (pe * pe);
          HESSIAN(tk + a - 1, tk + a) += nc * ghi * glo / (pe * pe);
        }
      }
    }
  }
}

void pairs::add_univariate(const model::Matrices &PAR, const GroupData &DATA, const Order ORDER, double &LL,
                           Eigen::VectorXd &GRADIENT, Eigen::MatrixXd &HESSIAN, Eigen::MatrixXd &SCORES,
                           const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS) {
  const model::Structure &S = PAR.structure;
  const model::Items &items = S.items;
  // standardised, the thresholds are model parameters
  if (S.standardised || DATA.ufreq.size() == 0) {
    univariate_margins(PAR.tau_std, items, DATA.ufreq, ORDER, LL, GRADIENT, HESSIAN, SCORES, ITEM_WEIGHTS);
    return;
  }
  const bool derivatives = ORDER != Order::value, hessian = ORDER == Order::hessian;
  const int nthr = items.nthr, ucells = items.cat.sum();
  // single-item views for the chain rule
  std::vector<Pair> item_views;
  item_views.reserve(derivatives ? S.p : 0);
  for (int k = 0; k < S.p && derivatives; k++) item_views.emplace_back(PAR, -1, true, k);
  // thresholds shifted by stratum
  for (int t = 0; t < DATA.strata.cols(); t++) {
    const auto xt = DATA.strata.col(t);
    const Eigen::VectorXd shift = PAR.pi_std * xt;
    Eigen::VectorXd tau_t = PAR.tau_std;
    for (int k = 0; k < S.p; k++) tau_t.segment(items.tau_offset(k), items.cat(k) - 1).array() -= shift(k);
    Eigen::VectorXd g = Eigen::VectorXd::Zero(nthr);
    Eigen::MatrixXd h = Eigen::MatrixXd::Zero(hessian ? nthr : 0, hessian ? nthr : 0);
    Eigen::MatrixXd us = Eigen::MatrixXd::Zero(SCORES.size() > 0 ? nthr : 0, ucells);
    univariate_margins(tau_t, items, DATA.ufreq.segment(t * ucells, ucells), ORDER, LL, g, h, us, ITEM_WEIGHTS);
    if (!derivatives) continue;
    // threshold derivatives to the model parameters
    for (int k = 0, uk = 0; k < S.p; uk += items.cat(k), k++) {
      const Pair &item = item_views[k];
      const int m = item.cat_k - 1, tk = item.tau_offset_k;
      const std::vector<int> I = item.parameter_indices();
      Eigen::MatrixXd Jk = item.jacobian.topRows(m);
      if (S.nx > 0) Jk.rowwise() -= Eigen::RowVectorXd(xt.transpose() * item.jacobian.middleRows(item.nloc + 1, S.nx));
      const Eigen::VectorXd gl = Jk.transpose() * g.segment(tk, m);
      for (std::size_t a = 0; a < I.size(); a++) GRADIENT(I[a]) += gl(a);
      for (int c = 0; c < items.cat(k) && us.size() > 0; c++) {
        const Eigen::VectorXd sl = Jk.transpose() * us.block(tk, uk + c, m, 1);
        for (std::size_t a = 0; a < I.size(); a++) SCORES(I[a], t * ucells + uk + c) += sl(a);
      }
      if (!hessian) continue;
      // curvature of the item's reduced form
      Eigen::VectorXd gu = Eigen::VectorXd::Zero(item.nreduced), gt = Eigen::VectorXd::Zero(item.nloc + 1), wk, wl;
      gt.head(m) = g.segment(tk, m);
      item.covariate_weights(xt, 0.0, 0.0, wk, wl);
      item.add_score(1.0, gt, wk, wl, gu);
      const Eigen::MatrixXd HL = Jk.transpose() * h.block(tk, tk, m, m) * Jk - reduced_curvature(PAR, item, gu);
      for (std::size_t a = 0; a < I.size(); a++) {
        for (std::size_t b = 0; b < I.size(); b++) HESSIAN(I[a], I[b]) += HL(a, b);
      }
    }
  }
}

// Fisher information of one item's thresholds.
// @param TAU Thresholds.
// @param TAU_OFFSET Offset of the item's thresholds.
// @param CAT Categories.
// @param ITEM_TOTAL_WEIGHT Total weight of the item.
static Eigen::MatrixXd item_univariate_fisher(const Eigen::Ref<const Eigen::VectorXd> TAU, const int TAU_OFFSET,
                                              const int CAT, const double ITEM_TOTAL_WEIGHT) {
  const int nthr = CAT - 1;
  Eigen::MatrixXd fisher = Eigen::MatrixXd::Zero(nthr, nthr);
  for (int a = 0; a < CAT; a++) {
    const bool has_upper = a < CAT - 1, has_lower = a > 0;
    const double hi = has_upper ? TAU(TAU_OFFSET + a) : 0.0;
    const double lo = has_lower ? TAU(TAU_OFFSET + a - 1) : 0.0;
    const double raw_pe = (has_upper ? binorm::normal_cdf(hi) : 1.0) - (has_lower ? binorm::normal_cdf(lo) : 0.0);
    const double pe = std::max(raw_pe, MIN_CELL_PROB);
    const double ghi = has_upper ? binorm::normal_pdf(hi) : 0.0;
    const double glo = has_lower ? -binorm::normal_pdf(lo) : 0.0;
    const double scale = ITEM_TOTAL_WEIGHT / pe;
    if (has_upper) fisher(a, a) += scale * ghi * ghi;
    if (has_lower) fisher(a - 1, a - 1) += scale * glo * glo;
    if (has_upper && has_lower) {
      fisher(a, a - 1) += scale * ghi * glo;
      fisher(a - 1, a) += scale * ghi * glo;
    }
  }
  return fisher;
}

void pairs::add_univariate_fisher(const model::Matrices &PAR, const GroupData &DATA,
                                  Eigen::MatrixXd *FISHER_MATRIX, Eigen::VectorXd *FISHER_DIAG,
                                  const Eigen::VectorXd *DIRECTION, Eigen::VectorXd *FISHER_PRODUCT,
                                  const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS,
                                  std::vector<Eigen::MatrixXd> *BLOCK_OUT,
                                  const std::vector<int> *BLOCK_ID,
                                  const std::vector<int> *LOCAL_POS) {
  if (DATA.ufreq.size() == 0) return;
  const model::Structure &S = PAR.structure;
  const model::Items &items = S.items;
  const int ucells = items.cat.sum();

  // standardised, the thresholds are model parameters
  if (S.standardised) {
    for (int k = 0, uk = 0; k < S.p; uk += items.cat(k), k++) {
      const double wk = ITEM_WEIGHTS.size() > 0 ? ITEM_WEIGHTS(k) : 1.0;
      if (wk <= 0.0) continue;
      const double total_w = wk * DATA.ufreq.segment(uk, items.cat(k)).sum();
      const int m = items.cat(k) - 1, tk = items.tau_offset(k);
      if (total_w <= 0.0 || m <= 0) continue;
      const Eigen::MatrixXd fk = item_univariate_fisher(PAR.tau_std, tk, items.cat(k), total_w);
      if (FISHER_MATRIX) FISHER_MATRIX->block(tk, tk, m, m) += fk;
      if (FISHER_DIAG) FISHER_DIAG->segment(tk, m) += fk.diagonal();
      if (BLOCK_OUT && BLOCK_ID && LOCAL_POS) {
        for (int b = 0; b < m; b++) {
          const int bid = (*BLOCK_ID)[tk + b], pb = (*LOCAL_POS)[tk + b];
          for (int a = 0; a < m; a++) {
            if ((*BLOCK_ID)[tk + a] == bid) (*BLOCK_OUT)[bid]((*LOCAL_POS)[tk + a], pb) += fk(a, b);
          }
        }
      }
      if (DIRECTION && FISHER_PRODUCT) FISHER_PRODUCT->segment(tk, m) += fk * DIRECTION->segment(tk, m);
    }
    return;
  }

  // single-item views for the chain rule
  std::vector<Pair> item_views;
  item_views.reserve(S.p);
  for (int k = 0; k < S.p; k++) item_views.emplace_back(PAR, -1, true, k);

  // thresholds shifted by stratum
  for (int t = 0; t < DATA.strata.cols(); t++) {
    const auto xt = DATA.strata.col(t);
    const Eigen::VectorXd shift = PAR.pi_std * xt;
    Eigen::VectorXd tau_t = PAR.tau_std;
    for (int k = 0; k < S.p; k++) tau_t.segment(items.tau_offset(k), items.cat(k) - 1).array() -= shift(k);
    for (int k = 0, uk = 0; k < S.p; uk += items.cat(k), k++) {
      const double wk = ITEM_WEIGHTS.size() > 0 ? ITEM_WEIGHTS(k) : 1.0;
      if (wk <= 0.0) continue;
      const double total_w = wk * DATA.ufreq.segment(t * ucells + uk, items.cat(k)).sum();
      const Pair &item = item_views[k];
      const int m = item.cat_k - 1, tk = item.tau_offset_k;
      if (total_w <= 0.0 || m <= 0) continue;
      const Eigen::MatrixXd fk = item_univariate_fisher(tau_t, tk, item.cat_k, total_w);
      const std::vector<int> I = item.parameter_indices();
      Eigen::MatrixXd Jk = item.jacobian.topRows(m);
      if (S.nx > 0) Jk.rowwise() -= Eigen::RowVectorXd(xt.transpose() * item.jacobian.middleRows(item.nloc + 1, S.nx));
      if (FISHER_MATRIX || (BLOCK_OUT && BLOCK_ID && LOCAL_POS)) {
        const Eigen::MatrixXd local_f = Jk.transpose() * fk * Jk;
        if (FISHER_MATRIX) {
          for (std::size_t b = 0; b < I.size(); b++) {
            for (std::size_t a = 0; a < I.size(); a++) (*FISHER_MATRIX)(I[a], I[b]) += local_f(a, b);
          }
        }
        if (BLOCK_OUT && BLOCK_ID && LOCAL_POS) {
          for (std::size_t b = 0; b < I.size(); b++) {
            const int bid = (*BLOCK_ID)[I[b]], pb = (*LOCAL_POS)[I[b]];
            for (std::size_t a = 0; a < I.size(); a++) {
              if ((*BLOCK_ID)[I[a]] == bid) (*BLOCK_OUT)[bid]((*LOCAL_POS)[I[a]], pb) += local_f(a, b);
            }
          }
        }
      }
      if (FISHER_DIAG) {
        const Eigen::MatrixXd fJ = fk * Jk;
        for (std::size_t a = 0; a < I.size(); a++) (*FISHER_DIAG)(I[a]) += Jk.col(a).dot(fJ.col(a));
      }
      if (DIRECTION && FISHER_PRODUCT) {
        Eigen::VectorXd v_loc(I.size());
        for (std::size_t a = 0; a < I.size(); a++) v_loc(a) = (*DIRECTION)(I[a]);
        const Eigen::VectorXd prod = Jk.transpose() * (fk * (Jk * v_loc));
        for (std::size_t a = 0; a < I.size(); a++) (*FISHER_PRODUCT)(I[a]) += prod(a);
      }
    }
  }
}
