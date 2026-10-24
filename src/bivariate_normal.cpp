#include "bivariate_normal.h"

#include <algorithm>

namespace {

// Integration nodes on [0, 1]. weights include 1 / (2 pi)
constexpr double QUAD_NODES[binorm::BvnormParams::NQ] = {
  0.04691008, 0.23076534, 0.5, 0.76923466, 0.95308992
};
constexpr double QUAD_WEIGHTS[binorm::BvnormParams::NQ] = {
  0.018854042, 0.038088059, 0.0452707394, 0.038088059, 0.018854042
};
constexpr double HIGH_CORR_THRESHOLD = 0.7;
constexpr double ASYMPTOTIC_FAC1 = 0.13298076;
constexpr double ASYMPTOTIC_FAC2 = 0.053051647;
constexpr double INV_SQRT_PI = 0.56418958354775628695;
constexpr double INV_TWO_PI = 0.15915494309189533577;

}

binorm::BvnormParams::BvnormParams(const double correlation)
  : rho(correlation),
    abs_rho(std::abs(correlation)),
    one_minus_rho_sq(std::max(0.0, 1.0 - correlation * correlation)),
    sd_cond(std::sqrt(one_minus_rho_sq)),
    inv_two_pi_sd(INV_TWO_PI / sd_cond),
    high_corr(abs_rho > HIGH_CORR_THRESHOLD) {
  // high |rho| for nodes on sqrt(1 - rho^2). low |rho| for nodes on rho
  if (high_corr) {
    for (int i = 0; i < NQ; i++) {
      const double r = sd_cond * QUAD_NODES[i];
      quad_rr[i] = r * r;
      quad_sqrt_1m_rr[i] = std::sqrt(std::max(0.0, 1.0 - quad_rr[i]));
      quad_weight[i] = QUAD_WEIGHTS[i];
    }
  } else {
    for (int i = 0; i < NQ; i++) {
      const double r = rho * QUAD_NODES[i];
      const double var = 1.0 - r * r;
      quad_rho[i] = r;
      quad_inv_var[i] = 1.0 / var;
      quad_weight[i] = QUAD_WEIGHTS[i] / std::sqrt(var);
    }
  }
}

double binorm::BvnormParams::pdf(const double a, const double b) const {
  if (one_minus_rho_sq <= 0.0) {
    return 0.0;
  }
  const double quad_form = a * a - 2.0 * rho * a * b + b * b;
  return std::exp(-0.5 * quad_form / one_minus_rho_sq) * inv_two_pi_sd;
}

double binorm::BvnormParams::cdf(const double a, const double b, const double cdf_a, const double cdf_b) const {
  // degenerate rho = +-1
  if (abs_rho >= 1.0) {
    if (rho >= 1.0) {
      return std::min(cdf_a, cdf_b);
    }
    return std::max(0.0, cdf_a + cdf_b - 1.0);
  }
  // low |rho| for Phi(a) Phi(b) plus the integral over [0, rho]
  if (!high_corr) {
    const double ab = a * b;
    const double half_sum_sq = 0.5 * (a * a + b * b);
    double integral = 0.0;
    for (int i = 0; i < NQ; i++) {
      integral += quad_weight[i] * std::exp((quad_rho[i] * ab - half_sum_sq) * quad_inv_var[i]);
    }
    return cdf_a * cdf_b + rho * integral;
  }

  // high |rho| for asymptotic expansion, b reflected for negative rho
  const double signed_b = rho < 0.0 ? -b : b;
  const double cross = a * signed_b;
  const double diff = std::abs(a - signed_b);
  const double half_diff_sq = 0.5 * diff * diff;
  const double scaled_diff = diff / sd_cond;
  const double aa = 0.5 - cross / 8.0;
  const double ab = 3.0 - 2.0 * aa * half_diff_sq;

  // scaled complementary error function exp(u^2) erfc(u)
  const double u = scaled_diff * INV_SQRT_2;
  double erfcx;
  if (u <= 25.0) {
    erfcx = std::exp(u * u) * std::erfc(u);
  } else {
    const double inv_u2 = 1.0 / (u * u);
    erfcx = (INV_SQRT_PI / u) * (1.0 - 0.5 * inv_u2 + 0.75 * inv_u2 * inv_u2);
  }

  const double base_exp = std::exp(-half_diff_sq / one_minus_rho_sq - 0.5 * cross);
  double integral = 0.5 * ASYMPTOTIC_FAC1 * scaled_diff * ab * erfcx * base_exp
    - ASYMPTOTIC_FAC2 * (ab + aa * one_minus_rho_sq) * base_exp;

  // quadrature correction to the expansion
  for (int i = 0; i < NQ; i++) {
    const double rr = quad_rr[i];
    const double s = quad_sqrt_1m_rr[i];
    const double term1 = std::exp(-half_diff_sq / rr - cross / (1.0 + s)) / s;
    const double term2 = std::exp(-half_diff_sq / rr - 0.5 * cross) * (1.0 + aa * rr);
    integral -= quad_weight[i] * (term1 - term2);
  }

  // add the rho = +-1 limit and undo the reflection
  const double cdf_signed_b = rho < 0.0 ? 1.0 - cdf_b : cdf_b;
  const double bv = integral * sd_cond + std::min(cdf_a, cdf_signed_b);
  return rho < 0.0 ? cdf_a - bv : bv;
}
