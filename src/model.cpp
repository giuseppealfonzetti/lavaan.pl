#include "model.h"

#include <algorithm>

static Eigen::VectorXd extended(const model::Structure &S, const Eigen::Ref<const Eigen::VectorXd> USER) {
  Eigen::VectorXd x = Eigen::VectorXd::Zero(S.d);
  for (int i = 0; i < S.d_user; i++) x(S.user_index[i]) = USER(i);
  return x;
}

template <typename T>
static T fill(T FIXED, const Eigen::Ref<const Eigen::VectorXd> X, int FIRST) {
  for (Eigen::Index i = 0; i < FIXED.size(); i++) {
    if (std::isnan(FIXED(i))) FIXED(i) = X(FIRST++);
  }
  return FIXED;
}

static Eigen::MatrixXd residual_cov(const model::Structure &S, const Eigen::Ref<const Eigen::VectorXd> X) {
  Eigen::MatrixXd theta = S.theta;
  for (int c = 1; c < S.p; c++) {
    for (int r = 0; r < c; r++) {
      if (S.rescov_index(r, c) >= 0) theta(r, c) = theta(c, r) = X(S.rescov_index(r, c));
    }
  }
  return theta;
}

model::Items::Items(const Eigen::Ref<const Eigen::VectorXd> CAT) : p(CAT.size()) {
  cat = CAT.cast<int>();
  // threshold offsets and numeric positions
  tau_offset.resize(p);
  numeric_index = Eigen::VectorXi::Constant(p, -1);
  for (int k = 0; k < p; k++) {
    tau_offset(k) = nthr;
    nthr += cat(k) - 1;
    if (cat(k) == 1) numeric_index(k) = nnum++;
  }
  // pairs and their cells in the tables
  const int max_pairs = p * (p - 1) / 2;
  pair_k.reserve(max_pairs);
  pair_l.reserve(max_pairs);
  cell_offset.reserve(max_pairs);
  for (int k = 1; k < p; k++) {
    for (int l = 0; l < k; l++) {
      pair_k.push_back(k);
      pair_l.push_back(l);
      cell_offset.push_back(ncell);
      if (cat(k) > 1 && cat(l) > 1) ncell += cat(k) * cat(l);
      npairs++;
    }
  }
}

model::Structure::Structure(const Rcpp::List &MODEL, const int NTHR) : nthr(NTHR) {
  if (NTHR < 0) Rcpp::stop("NTHR must be non-negative.");
  // model matrices from R
  lambda = Rcpp::as<Eigen::MatrixXd>(MODEL["lambda"]);
  const Eigen::MatrixXd psi = Rcpp::as<Eigen::MatrixXd>(MODEL["psi"]);
  beta = Rcpp::as<Eigen::MatrixXd>(MODEL["beta"]);
  theta = Rcpp::as<Eigen::MatrixXd>(MODEL["theta"]);
  nu = Rcpp::as<Eigen::VectorXd>(MODEL["nu"]);
  alpha = Rcpp::as<Eigen::VectorXd>(MODEL["alpha"]);
  const Eigen::VectorXd delta = Rcpp::as<Eigen::VectorXd>(MODEL["delta"]);
  gamma = Rcpp::as<Eigen::MatrixXd>(MODEL["gamma"]);
  kappa = Rcpp::as<Eigen::MatrixXd>(MODEL["kappa"]);
  rsd = Rcpp::as<std::vector<bool>>(MODEL["rsd"]);
  const Rcpp::IntegerVector implied = MODEL["implied"];
  // latent correlations and sizes
  const std::string lc = Rcpp::as<std::string>(MODEL["latcov"]);
  latcov = lc == "direct" ? LatCov::direct : lc == "lkj" ? LatCov::lkj : LatCov::none;
  p = lambda.rows();
  q = lambda.cols();
  // log-sds, log-scales and implied items, 0-based
  logsd.resize(q);
  implied_item.resize(q);
  for (int h = 0; h < q; h++) {
    logsd(h) = std::log(std::sqrt(psi(h, h)));
    implied_item[h] = Rcpp::IntegerVector::is_na(implied[h]) ? -1 : implied[h] - 1;
  }
  logscale.resize(p);
  for (int j = 0; j < p; j++) logscale(j) = std::log(rsd[j] ? std::sqrt(theta(j, j)) : delta(j));

  // free entries block by block, after the thresholds
  first.lambda = nthr;
  lambda_index.assign(p, std::vector<int>());
  lambda_factor.assign(p, std::vector<int>());
  for (int h = 0; h < q; h++) {
    for (int j = 0; j < p; j++) {
      if (std::isnan(lambda(j, h))) {
        lambda_index[j].push_back(first.lambda + nload);
        lambda_factor[j].push_back(h);
        nload++;
      }
    }
  }

  first.corr = first.lambda + nload;
  for (int c = 1; c < q && latcov != LatCov::none; c++) {
    for (int r = 0; r < c; r++) {
      corr_row.push_back(r);
      corr_col.push_back(c);
    }
  }
  ncorr = corr_row.size();

  first.logsd = first.corr + ncorr;
  for (int h = 0; h < q; h++) {
    if (std::isnan(logsd(h)) || implied_item[h] >= 0) logsd_factor.push_back(h);
  }
  nvar = logsd_factor.size();

  first.beta = first.logsd + nvar;
  for (int j = 0; j < beta.cols(); j++) {
    for (int i = 0; i < beta.rows(); i++) {
      if (beta(i, j) != 0.0) has_beta = true;
      if (std::isnan(beta(i, j))) {
        beta_row.push_back(i);
        beta_col.push_back(j);
      }
    }
  }
  nreg = beta_row.size();

  first.rescov = first.beta + nreg;
  rescov_index = Eigen::MatrixXi::Constant(p, p, -1);
  for (int c = 1; c < theta.cols(); c++) {
    for (int r = 0; r < c; r++) {
      if (theta(r, c) != 0.0) has_rescov = true;
      if (std::isnan(theta(r, c))) {
        rescov_index(r, c) = rescov_index(c, r) = first.rescov + nres;
        nres++;
      }
    }
  }

  first.nu = first.rescov + nres;
  nu_index.assign(p, -1);
  for (int j = 0; j < p; j++) {
    if (std::isnan(nu(j))) nu_index[j] = first.nu + nint++;
  }

  first.alpha = first.nu + nint;
  for (int h = 0; h < q; h++) {
    if (std::isnan(alpha(h))) alpha_factor.push_back(h);
  }
  nmean = alpha_factor.size();

  first.scale = first.alpha + nmean;
  scale_index.assign(p, -1);
  for (int j = 0; j < p; j++) {
    if (std::isnan(logscale(j))) scale_index[j] = first.scale + nscale++;
  }

  first.gamma = first.scale + nscale;
  nx = gamma.cols();
  for (int c = 0; c < nx; c++) {
    for (int h = 0; h < q; h++) {
      if (std::isnan(gamma(h, c))) {
        gamma_factor.push_back(h);
        gamma_covariate.push_back(c);
      }
    }
  }
  ngam = gamma_factor.size();

  first.kappa = first.gamma + ngam;
  kappa_index.assign(p, std::vector<int>());
  kappa_covariate.assign(p, std::vector<int>());
  for (int c = 0; c < nx; c++) {
    for (int j = 0; j < p; j++) {
      if (std::isnan(kappa(j, c))) {
        kappa_index[j].push_back(first.kappa + nkap++);
        kappa_covariate[j].push_back(c);
      }
    }
  }

  // implied variance slots and the user vector
  d = first.kappa + nkap;
  for (int s = 0; s < nvar; s++) {
    if (implied_item[logsd_factor[s]] >= 0) implied_slot.push_back(first.logsd + s);
  }
  nimplied = implied_slot.size();
  d_user = d - nimplied;
  ext_to_user.assign(d, -1);
  user_index.reserve(d_user);
  for (int i = 0, a = 0; i < d; i++) {
    if (a < nimplied && implied_slot[a] == i) {
      a++;
    } else {
      ext_to_user[i] = user_index.size();
      user_index.push_back(i);
    }
  }
  // standardised case, no means, scales or slopes
  standardised = std::none_of(rsd.begin(), rsd.end(), [](bool r) { return r; }) && nx == 0 &&
    nint + nmean + nscale == 0 && (nu.array() == 0.0).all() && (alpha.array() == 0.0).all() &&
    (logscale.array() == 0.0).all();
}

model::Structure::Structure(const Rcpp::List &MODEL, const Rcpp::List &DATA)
  : Structure(MODEL, Items(Rcpp::as<Eigen::VectorXd>(DATA["CAT"])).nthr) {
  items = Items(Rcpp::as<Eigen::VectorXd>(DATA["CAT"]));
  // zero slopes for a model without covariates on data with them
  const int ncov = Rcpp::as<Rcpp::NumericMatrix>(DATA["STRATA"]).nrow();
  if (nx == 0 && ncov > 0) {
    gamma = Eigen::MatrixXd::Zero(q, ncov);
    kappa = Eigen::MatrixXd::Zero(p, ncov);
    nx = ncov;
    standardised = false;
  } else if (nx != ncov) {
    Rcpp::stop("MODEL and DATA disagree on the number of covariates.");
  }
}

model::Matrices::Matrices(const Eigen::Ref<const Eigen::VectorXd> PARAMETER_VECTOR, const Structure &STRUCTURE)
  : structure(STRUCTURE) {
  const Structure &S = structure;
  const int p = S.p, q = S.q;
  user_vector = PARAMETER_VECTOR;
  // extended vector, implied slots left at zero
  const Eigen::VectorXd x = extended(S, user_vector);

  // thresholds, loadings and latent sds
  tau = x.head(S.nthr);
  const Eigen::MatrixXd lambda = fill(S.lambda, x, S.first.lambda);
  sd = S.logsd;
  for (int s = 0; s < S.nvar; s++) sd(S.logsd_factor[s]) = x(S.first.logsd + s);
  sd = sd.array().exp();

  // latent covariance, direct, uncorrelated or lkj
  if (S.latcov == LatCov::direct) {
    psi = sd.array().square().matrix().asDiagonal();
    for (int a = 0; a < S.ncorr; a++) {
      psi(S.corr_row[a], S.corr_col[a]) = psi(S.corr_col[a], S.corr_row[a]) = x(S.first.corr + a);
    }
  } else if (S.ncorr == 0) {
    chol = Eigen::MatrixXd::Identity(q, q);
    dchol = Eigen::MatrixXd::Zero(q, 0);
    psi = sd.array().square().matrix().asDiagonal();
  } else {
    lkj_z = Eigen::MatrixXd::Zero(q, q);
    for (int a = 0; a < S.ncorr; a++) lkj_z(S.corr_row[a], S.corr_col[a]) = std::tanh(x(S.first.corr + a));
    lkj_w = (1.0 - lkj_z.array().square()).sqrt().matrix();
    lkj_cumw = Eigen::MatrixXd::Ones(q, q);
    chol = Eigen::MatrixXd::Zero(q, q);
    for (int c = 0; c < q; c++) {
      for (int r = 1; r <= c; r++) lkj_cumw(r, c) = lkj_cumw(r - 1, c) * lkj_w(r - 1, c);
      for (int r = 0; r < c; r++) chol(r, c) = lkj_z(r, c) * lkj_cumw(r, c);
      chol(c, c) = lkj_cumw(c, c);
    }
    dchol = Eigen::MatrixXd::Zero(q, S.ncorr);
    for (int a = 0; a < S.ncorr; a++) {
      const int r = S.corr_row[a], c = S.corr_col[a];
      dchol(r, a) = lkj_cumw(r, c) * lkj_w(r, c) * lkj_w(r, c);
      for (int i = r + 1; i <= c; i++) dchol(i, a) = -chol(i, c) * lkj_z(r, c);
    }
    psi = sd.asDiagonal() * chol.transpose() * chol * sd.asDiagonal();
  }

  // (I - B)^-1
  if (S.has_beta) {
    ib_inv = (Eigen::MatrixXd::Identity(q, q) - fill(S.beta, x, S.first.beta)).inverse();
  } else {
    ib_inv = Eigen::MatrixXd::Identity(q, q);
  }

  // implied latent variances and their jacobian on the user vector
  const int ni = S.nimplied;
  implied_jacobian = Eigen::MatrixXd::Zero(ni, S.d_user);
  if (ni > 0) {
    std::vector<int> implied_factors(ni);
    Eigen::VectorXd target_var(ni), residual_var_rhs(ni);
    for (int a = 0; a < ni; a++) {
      implied_factors[a] = S.logsd_factor[S.implied_slot[a] - S.first.logsd];
      const int j = S.implied_item[implied_factors[a]];
      const double loading_sq = lambda(j, implied_factors[a]) * lambda(j, implied_factors[a]);
      target_var(a) = std::exp(-2.0 * (S.scale_index[j] >= 0 ? x(S.scale_index[j]) : S.logscale(j))) / loading_sq;
      psi(implied_factors[a], implied_factors[a]) = 0.0;
    }
    const Eigen::MatrixXd cov_without_implied = ib_inv * psi * ib_inv.transpose();
    Eigen::MatrixXd system_mat(ni, ni);
    for (int a = 0; a < ni; a++) {
      residual_var_rhs(a) = target_var(a) - cov_without_implied(implied_factors[a], implied_factors[a]);
      for (int b = 0; b < ni; b++) {
        system_mat(a, b) = ib_inv(implied_factors[a], implied_factors[b]) * ib_inv(implied_factors[a], implied_factors[b]);
      }
    }
    const Eigen::PartialPivLU<Eigen::MatrixXd> lu(system_mat);
    const Eigen::VectorXd solved_var = lu.solve(residual_var_rhs);
    for (int a = 0; a < ni; a++) {
      psi(implied_factors[a], implied_factors[a]) = solved_var(a);
      sd(implied_factors[a]) = solved_var(a) > 0.0 ? std::sqrt(solved_var(a)) : std::numeric_limits<double>::quiet_NaN();
    }
    const Eigen::MatrixXd total_cov = ib_inv * psi * ib_inv.transpose();
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(ni, S.d_user);
    for (int a = 0; a < ni; a++) {
      const int k = implied_factors[a], j = S.implied_item[k];
      for (int b = 0; b < S.nreg; b++) {
        rhs(a, S.ext_to_user[S.first.beta + b]) = -2.0 * ib_inv(k, S.beta_row[b]) * total_cov(S.beta_col[b], k);
      }
      for (int c = 0; c < S.ncorr && S.latcov == LatCov::direct; c++) {
        rhs(a, S.ext_to_user[S.first.corr + c]) = -2.0 * ib_inv(k, S.corr_row[c]) * ib_inv(k, S.corr_col[c]);
      }
      for (int s = 0; s < S.nvar; s++) {
        const int h = S.logsd_factor[s], u = S.ext_to_user[S.first.logsd + s];
        if (u >= 0) rhs(a, u) = -2.0 * sd(h) * sd(h) * ib_inv(k, h) * ib_inv(k, h);
      }
      if (S.scale_index[j] >= 0) rhs(a, S.ext_to_user[S.scale_index[j]]) = -2.0 * target_var(a);
    }
    implied_jacobian = lu.solve(rhs).array().colwise() / (2.0 * solved_var.array());
  }

  // loadings through the regressions and common variances
  lambda_ib_inv = S.has_beta ? Eigen::MatrixXd(lambda * ib_inv) : lambda;
  lambda_ib_inv_psi = lambda_ib_inv * psi;
  common_var = lambda_ib_inv_psi.cwiseProduct(lambda_ib_inv).rowwise().sum();
  if (S.latcov != LatCov::direct) {
    scaled_lambda_ib_inv = lambda_ib_inv * sd.asDiagonal();
    chol_scaled_lambda = S.ncorr == 0
      ? scaled_lambda_ib_inv
      : Eigen::MatrixXd(scaled_lambda_ib_inv * chol.transpose());
  }

  // residual covariances
  if (S.has_rescov) {
    theta = residual_cov(S, x);
    theta.diagonal().setZero();
  }

  // means, scales, standardised thresholds and slopes
  tau_std = tau;
  pi_std.resize(p, S.nx);
  if (!S.standardised) {
    const Eigen::VectorXd nu = fill(S.nu, x, S.first.nu), logscale = fill(S.logscale, x, S.first.scale);
    alpha = fill(S.alpha, x, S.first.alpha);
    mu = nu + lambda_ib_inv * alpha;
    residual_var = (2.0 * logscale).array().exp();
    scale = logscale.array().exp();
    for (int j = 0; j < p; j++) {
      if (S.rsd[j]) {
        const double total_var = common_var(j) + residual_var(j);
        scale(j) = total_var > 0.0 ? 1.0 / std::sqrt(total_var) : std::numeric_limits<double>::quiet_NaN();
      }
    }
    location = -scale.cwiseProduct(mu);
    for (int j = 0; j < S.items.p; j++) {
      for (int c = 0; c < S.items.cat(j) - 1; c++) {
        const int t = S.items.tau_offset(j) + c;
        tau_std(t) = scale(j) * (tau(t) - mu(j));
      }
    }
    gamma = fill(S.gamma, x, S.first.gamma);
    pi = lambda_ib_inv * gamma + fill(S.kappa, x, S.first.kappa);
    pi_std = scale.asDiagonal() * pi;
  }

  // loading rows by free loadings and regressions
  lambda_jacobian.resize(p);
  for (int j = 0; j < p; j++) {
    const int nl = S.lambda_index[j].size();
    lambda_jacobian[j].resize(q, nl + S.nreg);
    for (int a = 0; a < nl; a++) lambda_jacobian[j].col(a) = ib_inv.row(S.lambda_factor[j][a]).transpose();
    for (int b = 0; b < S.nreg; b++) {
      lambda_jacobian[j].col(nl + b) = lambda_ib_inv(j, S.beta_row[b]) * ib_inv.row(S.beta_col[b]).transpose();
    }
  }
}

Eigen::MatrixXd model::Matrices::to_user(const Eigen::Ref<const Eigen::MatrixXd> M) const {
  const Structure &S = structure;
  if (S.nimplied == 0) return M;
  Eigen::MatrixXd out(S.d_user, M.cols());
  for (int i = 0; i < S.d_user; i++) out.row(i) = M.row(S.user_index[i]);
  for (int a = 0; a < S.nimplied; a++) out += implied_jacobian.row(a).transpose() * M.row(S.implied_slot[a]);
  return out;
}

Eigen::MatrixXd model::Matrices::to_user_symmetric(const Eigen::Ref<const Eigen::MatrixXd> M) const {
  if (structure.nimplied == 0) return M;
  return to_user(Eigen::MatrixXd(to_user(M).transpose()));
}

Eigen::VectorXd model::Matrices::from_user(const Eigen::Ref<const Eigen::VectorXd> V) const {
  const Structure &S = structure;
  if (S.nimplied == 0) return V;
  Eigen::VectorXd out = Eigen::VectorXd::Zero(S.d);
  for (int i = 0; i < S.d_user; i++) out(S.user_index[i]) = V(i);
  const Eigen::VectorXd implied_step = implied_jacobian * V;
  for (int a = 0; a < S.nimplied; a++) out(S.implied_slot[a]) = implied_step(a);
  return out;
}

Eigen::VectorXd model::Matrices::to_user_diagonal(const Eigen::Ref<const Eigen::VectorXd> D) const {
  const Structure &S = structure;
  if (S.nimplied == 0) return D;
  Eigen::VectorXd out(S.d_user);
  for (int i = 0; i < S.d_user; i++) out(i) = D(S.user_index[i]);
  for (int a = 0; a < S.nimplied; a++) {
    out += D(S.implied_slot[a]) * implied_jacobian.row(a).transpose().cwiseAbs2();
  }
  return out;
}

Eigen::MatrixXd model::Matrices::hessian_to_user(const Eigen::Ref<const Eigen::MatrixXd> H,
                                                 const Eigen::Ref<const Eigen::VectorXd> G) const {
  const Structure &S = structure;
  Eigen::MatrixXd out = to_user_symmetric(H);
  if (S.nimplied == 0) return out;
  Eigen::VectorXd g(S.nimplied);
  for (int a = 0; a < S.nimplied; a++) g(a) = G(S.implied_slot[a]);
  // second-order term, implied jacobian by central differences
  for (int i = 0; i < S.d_user; i++) {
    const int e = S.user_index[i];
    if (e < S.first.corr || (e >= S.first.rescov && e < S.first.scale) || e >= S.first.gamma) continue;
    const double step = 1e-5 * std::max(1.0, std::abs(user_vector(i)));
    Eigen::VectorXd up = user_vector, down = user_vector;
    up(i) += step;
    down(i) -= step;
    const Matrices plus(up, S), minus(down, S);
    out.row(i) -= g.transpose() * (plus.implied_jacobian - minus.implied_jacobian) / (2.0 * step);
  }
  return out;
}

model::Groups::Groups(const Rcpp::List &MODEL, const Rcpp::List &DATA) : ngroups(MODEL.size()) {
  structure.reserve(ngroups);
  parameter_offset.reserve(ngroups);
  pair_offset.reserve(ngroups);
  for (int g = 0; g < ngroups; g++) {
    const Rcpp::List data = DATA[g];
    structure.emplace_back(Rcpp::as<Rcpp::List>(MODEL[g]), data);
    parameter_offset.push_back(d);
    pair_offset.push_back(npairs);
    d += structure[g].d_user;
    npairs += structure[g].items.npairs;
    n += Rcpp::as<double>(data["N"]);
  }
}

std::vector<model::Matrices> model::Groups::matrices(const Eigen::Ref<const Eigen::VectorXd> PARAMETER_VECTOR) const {
  if (PARAMETER_VECTOR.size() != d) {
    Rcpp::stop("PARAMETER_VECTOR has length %d, the model has %d parameters.", (int)PARAMETER_VECTOR.size(), d);
  }
  std::vector<Matrices> out;
  out.reserve(ngroups);
  for (int g = 0; g < ngroups; g++) {
    out.emplace_back(PARAMETER_VECTOR.segment(parameter_offset[g], structure[g].d_user), structure[g]);
  }
  return out;
}

model::Groups::Groups(const Rcpp::List &MODEL, const int NTHR) : ngroups(MODEL.size()) {
  structure.reserve(ngroups);
  parameter_offset.reserve(ngroups);
  for (int g = 0; g < ngroups; g++) {
    structure.emplace_back(Rcpp::as<Rcpp::List>(MODEL[g]), NTHR);
    parameter_offset.push_back(d);
    d += structure[g].d_user;
  }
}

static Rcpp::List lavaan_matrices(const model::Matrices &PAR, const bool DELTA) {
  const model::Structure &S = PAR.structure;
  const Eigen::VectorXd x = extended(S, PAR.user_vector);
  // free slots into the model's fixed matrices
  const Eigen::VectorXd logscale = fill(S.logscale, x, S.first.scale);
  // residual variances or deltas from log scales
  Eigen::MatrixXd theta = residual_cov(S, x);
  Eigen::VectorXd delta = logscale.array().exp();
  for (int j = 0; j < S.p; j++) {
    if (S.rsd[j]) {
      theta(j, j) = std::exp(2.0 * logscale(j));
      delta(j) = 1.0;
    }
  }
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("tau") = PAR.tau, Rcpp::Named("lambda") = fill(S.lambda, x, S.first.lambda),
    Rcpp::Named("psi") = PAR.psi, Rcpp::Named("beta") = fill(S.beta, x, S.first.beta), Rcpp::Named("theta") = theta,
    Rcpp::Named("nu") = fill(S.nu, x, S.first.nu), Rcpp::Named("alpha") = fill(S.alpha, x, S.first.alpha));
  if (DELTA) out.push_back(Rcpp::wrap(delta), "delta");
  if (S.nx > 0) {
    out.push_back(Rcpp::wrap(fill(S.gamma, x, S.first.gamma)), "gamma");
    out.push_back(Rcpp::wrap(fill(S.kappa, x, S.first.kappa)), "kappa");
  }
  return out;
}

static Eigen::MatrixXd lavaan_jacobian(const model::Matrices &PAR) {
  const model::Structure &S = PAR.structure;
  Eigen::MatrixXd J = Eigen::MatrixXd::Identity(S.d_user, S.d_user);
  const Eigen::VectorXd logscale = fill(S.logscale, extended(S, PAR.user_vector), S.first.scale);
  // variances and scales on the diagonal
  std::vector<int> logsd_user(S.q, -1);
  for (int s = 0; s < S.nvar; s++) {
    const int u = S.ext_to_user[S.first.logsd + s], h = S.logsd_factor[s];
    logsd_user[h] = u;
    if (u >= 0) J(u, u) = 2.0 * PAR.psi(h, h);
  }
  for (int j = 0; j < S.p; j++) {
    if (S.scale_index[j] < 0) continue;
    const int u = S.ext_to_user[S.scale_index[j]];
    J(u, u) = S.rsd[j] ? 2.0 * std::exp(2.0 * logscale(j)) : std::exp(logscale(j));
  }
  // lkj correlations to covariances, with their log-sd columns
  if (S.latcov == model::LatCov::lkj && S.ncorr > 0) {
    // dR = U'dU + dU'U, kept on the upper triangle
    const Eigen::MatrixXd G = PAR.chol.transpose() * PAR.dchol;
    for (int a = 0; a < S.ncorr; a++) {
      const int r = S.corr_row[a], c = S.corr_col[a], u = S.ext_to_user[S.first.corr + a];
      for (int b = 0; b < S.ncorr; b++) {
        const int cb = S.corr_col[b];
        J(u, S.ext_to_user[S.first.corr + b]) =
          PAR.sd(r) * PAR.sd(c) * ((cb == c ? G(r, b) : 0.0) + (cb == r ? G(c, b) : 0.0));
      }
      if (logsd_user[r] >= 0) J(u, logsd_user[r]) = PAR.psi(r, c);
      if (logsd_user[c] >= 0) J(u, logsd_user[c]) = PAR.psi(r, c);
    }
  }
  return J;
}

// [[Rcpp::export]]
Rcpp::List cpp_vector_to_matrices(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL,
                                  const int NTHR) {
  const model::Groups groups(MODEL, NTHR);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  Rcpp::List out(groups.ngroups);
  for (int g = 0; g < groups.ngroups; g++) {
    const Rcpp::List m = MODEL[g];
    out[g] = lavaan_matrices(pars[g], Rcpp::as<std::string>(m["parameterization"]) == "delta");
  }
  return out;
}

// [[Rcpp::export]]
Eigen::MatrixXd cpp_transform_jacobian(const Eigen::Map<Eigen::VectorXd> PARAMETER_VECTOR, const Rcpp::List MODEL,
                                       const int NTHR) {
  const model::Groups groups(MODEL, NTHR);
  const std::vector<model::Matrices> pars = groups.matrices(PARAMETER_VECTOR);
  Eigen::MatrixXd J = Eigen::MatrixXd::Zero(groups.d, groups.d);
  for (int g = 0; g < groups.ngroups; g++) {
    const int off = groups.parameter_offset[g], d = groups.structure[g].d_user;
    J.block(off, off, d, d) = lavaan_jacobian(pars[g]);
  }
  return J;
}

// Unconstrained LKJ parameters from a latent correlation matrix.
// [[Rcpp::export]]
Eigen::VectorXd cpp_lkj_inv(const Eigen::Map<Eigen::MatrixXd> CORR) {
  const int q = CORR.cols();
  const Eigen::LLT<Eigen::MatrixXd> llt(CORR);
  if (!CORR.allFinite() || llt.info() != Eigen::Success) Rcpp::stop("CORR is not positive definite.");
  const Eigen::MatrixXd U = llt.matrixU();
  Eigen::MatrixXd z = Eigen::MatrixXd::Zero(q, q);
  Eigen::VectorXd out(q * (q - 1) / 2);
  for (int s = 1, a = 0; s < q; s++) {
    for (int r = 0; r < s; r++, a++) {
      double denom = 1.0;
      for (int i = 0; i < r; i++) denom *= std::sqrt(std::max(1.0 - z(i, s) * z(i, s), 1e-24));
      z(r, s) = std::max(std::min(U(r, s) / denom, 1.0 - 1e-12), -1.0 + 1e-12);
      out(a) = std::atanh(z(r, s));
    }
  }
  return out;
}
