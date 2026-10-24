#ifndef BIVARIATE_NORMAL_H
#define BIVARIATE_NORMAL_H

#include <cmath>

namespace binorm {

constexpr double INV_SQRT_2PI = 0.39894228040143267794;
constexpr double INV_SQRT_2 = 0.70710678118654752440;

// Standard normal density.
// @param x Evaluation point.
inline double normal_pdf(const double x) {
  return std::exp(-0.5 * x * x) * INV_SQRT_2PI;
}

// Standard normal distribution function.
// @param x Evaluation point.
inline double normal_cdf(const double x) {
  return 0.5 * std::erfc(-x * INV_SQRT_2);
}

// Standard bivariate normal with correlation rho. Terms cached per pair.
struct BvnormParams {
  static constexpr int NQ = 5;
  double rho;
  double abs_rho;
  double one_minus_rho_sq;
  double sd_cond;
  double inv_two_pi_sd;
  // quadrature terms; each branch of cdf reads its own arrays
  double quad_rho[NQ];
  double quad_inv_var[NQ];
  double quad_weight[NQ];
  double quad_rr[NQ];
  double quad_sqrt_1m_rr[NQ];
  bool high_corr;

  // Cache the quadrature terms for one correlation.
  // @param correlation Pair correlation.
  explicit BvnormParams(double correlation);

  // Bivariate density at (a, b).
  // @param a First bound.
  // @param b Second bound.
  double pdf(double a, double b) const;
  
  // Bivariate distribution function at (a, b).
  // @param a First bound.
  // @param b Second bound.
  // @param cdf_a Univariate cdf at a.
  // @param cdf_b Univariate cdf at b.
  double cdf(double a, double b, double cdf_a, double cdf_b) const;
};

}

#endif
