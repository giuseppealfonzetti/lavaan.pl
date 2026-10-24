#ifndef PAIRS_H
#define PAIRS_H

#include <RcppEigen.h>

#include "bivariate_normal.h"
#include "model.h"

namespace pairs {

// Highest derivative to compute.
enum class Order { value, gradient, hessian };

// One group's data from R, as tables and as unit rows.
struct GroupData {
  const Eigen::Map<Eigen::VectorXd> freq, ufreq, stratum, weights;
  const Eigen::Map<Eigen::MatrixXd> strata, responses;
  const bool tables;
  const double total_weight;
  const bool has_missing;
  // Map the group's data list.
  // @param DATA Group data list from cpp_inputs().
  explicit GroupData(const Rcpp::List DATA);
};

// Reduced form of the items. Standardised thresholds, covariate slopes,
// numeric item locations and scales.
struct Reduced {
  const Eigen::Ref<const Eigen::VectorXd> tau;
  const Eigen::Ref<const Eigen::MatrixXd> slope;
  const Eigen::Ref<const Eigen::VectorXd> location, scale;
  // Reduced form implied by the model.
  // @param PAR Model matrices.
  explicit Reduced(const model::Matrices &PAR)
    : tau(PAR.tau_std), slope(PAR.pi_std), location(PAR.location), scale(PAR.scale) {}
  // Reduced form given directly, for the saturated model.
  // @param TAU Thresholds.
  // @param SLOPE Slopes, items by covariates.
  // @param LOCATION Numeric item locations.
  // @param SCALE Numeric item scales.
  Reduced(const Eigen::Ref<const Eigen::VectorXd> TAU, const Eigen::Ref<const Eigen::MatrixXd> SLOPE,
          const Eigen::Ref<const Eigen::VectorXd> LOCATION, const Eigen::Ref<const Eigen::VectorXd> SCALE)
    : tau(TAU), slope(SLOPE), location(LOCATION), scale(SCALE) {}
  // Covariate shift of one item's thresholds.
  // @param X Covariates of one stratum.
  // @param K Item.
  double shift(const Eigen::Ref<const Eigen::VectorXd> X, const int K) const {
    return X.dot(slope.row(K).transpose());
  }
};

// Positions in the saturated parameter vector. Thresholds, slopes, numeric
// locations and scales, then pair correlations.
struct ReducedIndex {
  const model::Items &items;
  const int nx, size;
  // Index for one group.
  // @param ITEMS Item layout.
  // @param NX Number of covariates.
  ReducedIndex(const model::Items &ITEMS, const int NX)
    : items(ITEMS), nx(NX), size(ITEMS.nthr + NX * ITEMS.p + 2 * ITEMS.nnum) {}
  // Slope of item K on covariate C.
  // @param C Covariate.
  // @param K Item.
  int slope(const int C, const int K) const { return items.nthr + C * items.p + K; }
  // Location of numeric item K.
  // @param K Item.
  int location(const int K) const { return items.nthr + nx * items.p + items.numeric_index(K); }
  // Scale of numeric item K.
  // @param K Item.
  int scale(const int K) const { return location(K) + items.nnum; }
  // Correlation of pair R.
  // @param R Pair.
  int rho(const int R) const { return size + R; }
};

// Per-unit buffers, reused across units.
struct UnitWork {
  Eigen::VectorXd score, cell_score, weights_k, weights_l;
  Eigen::MatrixXd info, cell_hessian;
};

// Bivariate normal cdf and its derivatives on one pair's threshold grid.
struct Grid {
  int cat_k = 0, cat_l = 0;
  Order order = Order::value;
  binorm::BvnormParams bvnorm;
  // bounds, univariate cdf and density per category boundary
  Eigen::VectorXd bound_k, bound_l, cdf_k, cdf_l, density_k, density_l;
  // cdf and its derivatives in the two bounds and rho at each grid point
  Eigen::MatrixXd cdf, cdf_a, cdf_b, cdf_rho, cdf_aa, cdf_bb, cdf_ab, cdf_arho, cdf_brho, cdf_rhorho;
  // Allocate the grid for one pair.
  // @param CAT_K Categories of item k.
  // @param CAT_L Categories of item l.
  // @param RHO Pair correlation.
  // @param ORDER Derivative order.
  Grid(int CAT_K, int CAT_L, double RHO, Order ORDER);
  // Fill rows S0 to S1 and columns T0 to T1 at the given thresholds.
  // @param TAU Thresholds.
  // @param TAU_K Offset of item k's thresholds.
  // @param TAU_L Offset of item l's thresholds.
  // @param SHIFT_K Covariate shift of item k.
  // @param SHIFT_L Covariate shift of item l.
  // @param S0 First row.
  // @param S1 Last row.
  // @param T0 First column.
  // @param T1 Last column.
  void fill(const Eigen::Ref<const Eigen::VectorXd> TAU, int TAU_K, int TAU_L, double SHIFT_K,
            double SHIFT_L, int S0, int S1, int T0, int T1);
  // Probability of one cell, with derivatives in the thresholds and rho.
  // @param SK Category of item k.
  // @param SL Category of item l.
  // @param GRADIENT First derivatives.
  // @param HESSIAN Second derivatives.
  double cell_probability(int SK, int SL, Eigen::VectorXd &GRADIENT, Eigen::MatrixXd &HESSIAN) const;
};

// One item pair, or one item, with the chain rule from its reduced form to
// its local parameters (its thresholds, then theta_index).
struct Pair {
  // items, categories and reduced-form layout
  int index = -1, k = 0, l = 0, cat_k = 0, cat_l = 0;
  int tau_offset_k = 0, tau_offset_l = 0, nthr = 0, nloc_k = 0, nloc_l = 0, nloc = 0;
  int nslope_k = 0, nslope_l = 0, nreduced = 0, cell_offset = 0;
  // positions in the local parameters
  int first_corr = 0, first_beta = 0, nlocal = 0, ncov_local = 0;
  int first_alpha = 0, scale_pos_k = -1, scale_pos_l = -1, first_gamma = 0, nx = 0;
  // item types, pair correlation and latent covariance
  bool standardised = false, numeric_k = false, numeric_l = false;
  double rho = 0.0, cov = 0.0;
  // local parameter indices and derivatives of the reduced form
  std::vector<int> theta_index;
  Eigen::MatrixXd d_lambda_row_k, d_lambda_row_l, jacobian, d_pi_k, d_pi_l;
  Eigen::VectorXd row_k, row_l, chol_row_k, chol_row_l, d_cov, d_cov_full;
  Eigen::VectorXd d_mu_k, d_mu_l, d_var_k, d_var_l, d_scale_k, d_scale_l;

  // Pair at the model's parameters.
  // @param PAR Model matrices.
  // @param INDEX Pair index.
  // @param DERIVATIVES Build the chain-rule terms.
  // @param ITEM Item for a single-item view, -1 for a pair.
  Pair(const model::Matrices &PAR, int INDEX, bool DERIVATIVES, int ITEM = -1);
  // Pair of the saturated model, without the chain rule.
  // @param ITEMS Item layout.
  // @param INDEX Pair index.
  // @param RHO Pair correlation.
  // @param NX Number of covariates.
  Pair(const model::Items &ITEMS, int INDEX, double RHO, int NX);
  // Model parameter index of each local parameter.
  std::vector<int> parameter_indices() const;
  // Map a reduced-form score to the local parameters.
  // @param V Reduced-form score.
  Eigen::VectorXd to_local(const Eigen::Ref<const Eigen::VectorXd> V) const;
  // Map a reduced-form score to the local parameters, into OUTPUT.
  // @param V Reduced-form score.
  // @param OUTPUT Local score.
  void to_local_into(const Eigen::Ref<const Eigen::VectorXd> V, Eigen::VectorXd &OUTPUT) const;
  // Set the reduced-form sizes from the categories.
  // @param NX Number of covariates.
  void set_reduced_dims(int NX);
  // One unit's weights from location scores to slope and scale scores.
  // @param X Covariates.
  // @param YK Response on item k.
  // @param YL Response on item l.
  // @param WK Weights of item k.
  // @param WL Weights of item l.
  void covariate_weights(const Eigen::Ref<const Eigen::VectorXd> X, double YK, double YL,
                         Eigen::VectorXd &WK, Eigen::VectorXd &WL) const;
  // Add N times a location score to the reduced-form score.
  // @param N Weight.
  // @param G Score in the locations and rho.
  // @param WK Weights of item k.
  // @param WL Weights of item l.
  // @param OUTPUT Reduced-form score.
  void add_score(double N, const Eigen::Ref<const Eigen::VectorXd> G,
                 const Eigen::Ref<const Eigen::VectorXd> WK, const Eigen::Ref<const Eigen::VectorXd> WL,
                 Eigen::VectorXd &OUTPUT) const;
  // Add N times a location information to the reduced-form information.
  // @param N Weight.
  // @param M Information in the locations and rho.
  // @param WK Weights of item k.
  // @param WL Weights of item l.
  // @param OUTPUT Reduced-form information.
  void add_info(double N, const Eigen::Ref<const Eigen::MatrixXd> M,
                const Eigen::Ref<const Eigen::VectorXd> WK, const Eigen::Ref<const Eigen::VectorXd> WL,
                Eigen::MatrixXd &OUTPUT) const;
  // Add the log-scale terms of numeric items.
  // @param N Weight.
  // @param SCALE Item scales.
  // @param SCORE Reduced-form score.
  // @param INFO Reduced-form information, or null.
  void add_log_scale(double N, const Eigen::Ref<const Eigen::VectorXd> SCALE,
                     Eigen::VectorXd &SCORE, Eigen::MatrixXd *INFO) const;
  // One unit's reduced-form score from the location score in WORK.
  // @param X Covariates.
  // @param YK Response on item k.
  // @param YL Response on item l.
  // @param SCALE Item scales.
  // @param WORK Unit buffers.
  // @param SCORE Reduced-form score, overwritten.
  void unit_score(const Eigen::Ref<const Eigen::VectorXd> X, double YK, double YL,
                  const Eigen::Ref<const Eigen::VectorXd> SCALE, UnitWork &WORK, Eigen::VectorXd &SCORE) const;
};

// Hessian of the pair's latent covariance in the local parameters.
// @param PAR Model matrices.
// @param PAIR Pair.
Eigen::MatrixXd cov_hessian(const model::Matrices &PAR, const Pair &PAIR);

// Second derivatives of the reduced form, weighted by SCORE.
// @param PAR Model matrices.
// @param PAIR Pair.
// @param SCORE Reduced-form score.
Eigen::MatrixXd reduced_curvature(const model::Matrices &PAR, const Pair &PAIR,
                                  const Eigen::Ref<const Eigen::VectorXd> SCORE);

// One unit's log-likelihood on one pair. Location score and information go
// to WORK.
// @param REDUCED Reduced form.
// @param DATA Group data.
// @param PAIR Pair.
// @param GRID Grid for ordinal pairs, null otherwise.
// @param UNIT Unit row.
// @param ORDER Derivative order.
// @param WORK Unit buffers.
double unit_loglik(const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR, Grid *GRID,
                   int UNIT, Order ORDER, UnitWork &WORK);

// Add one pair's log-likelihood, reduced-form score and information.
// @param ITEMS Item layout.
// @param REDUCED Reduced form.
// @param DATA Group data.
// @param PAIR Pair.
// @param ORDER Derivative order.
// @param LL Log-likelihood.
// @param SCORE Reduced-form score.
// @param INFO Reduced-form information.
// @param CELL_SCORES Local score per table cell, or null.
// @param PATTERN_SCORES Location score per table cell, or null.
void pair_loglik(const model::Items &ITEMS, const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR,
                 Order ORDER, double &LL, Eigen::VectorXd &SCORE, Eigen::MatrixXd &INFO,
                 Eigen::MatrixXd *CELL_SCORES = nullptr, Eigen::MatrixXd *PATTERN_SCORES = nullptr);

// Add one pair's Fisher information in the reduced form.
// @param ITEMS Item layout.
// @param REDUCED Reduced form.
// @param DATA Group data.
// @param PAIR Pair.
// @param FISHER Reduced-form information.
void pair_fisher(const model::Items &ITEMS, const Reduced &REDUCED, const GroupData &DATA, const Pair &PAIR,
                 Eigen::MatrixXd &FISHER);

// Add the univariate margins with derivatives in the thresholds.
// @param TAU Thresholds.
// @param ITEMS Item layout.
// @param UFREQ Univariate category frequencies.
// @param ORDER Derivative order.
// @param LL Log-likelihood.
// @param GRADIENT Threshold gradient.
// @param HESSIAN Threshold information.
// @param SCORES Threshold score per category, or empty.
// @param ITEM_WEIGHTS Item weights, empty for 1.
void univariate_margins(const Eigen::Ref<const Eigen::VectorXd> TAU, const model::Items &ITEMS,
                        const Eigen::Ref<const Eigen::VectorXd> UFREQ, Order ORDER, double &LL,
                        Eigen::VectorXd &GRADIENT, Eigen::MatrixXd &HESSIAN, Eigen::MatrixXd &SCORES,
                        const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS = Eigen::VectorXd());

// Add the univariate margins with derivatives in the model parameters.
// @param PAR Model matrices.
// @param DATA Group data.
// @param ORDER Derivative order.
// @param LL Log-likelihood.
// @param GRADIENT Model gradient.
// @param HESSIAN Model information.
// @param SCORES Model score per category, or empty.
// @param ITEM_WEIGHTS Item weights, empty for 1.
void add_univariate(const model::Matrices &PAR, const GroupData &DATA, Order ORDER, double &LL,
                    Eigen::VectorXd &GRADIENT, Eigen::MatrixXd &HESSIAN, Eigen::MatrixXd &SCORES,
                    const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS = Eigen::VectorXd());

// Add the univariate Fisher information in the outputs that are not null.
// @param PAR Model matrices.
// @param DATA Group data.
// @param FISHER_MATRIX Full matrix.
// @param FISHER_DIAG Diagonal.
// @param DIRECTION Vector for the product.
// @param FISHER_PRODUCT Product with DIRECTION.
// @param ITEM_WEIGHTS Item weights, empty for 1.
// @param BLOCK_OUT Diagonal blocks.
// @param BLOCK_ID Block of each parameter.
// @param LOCAL_POS Position of each parameter in its block.
void add_univariate_fisher(const model::Matrices &PAR, const GroupData &DATA,
                           Eigen::MatrixXd *FISHER_MATRIX, Eigen::VectorXd *FISHER_DIAG,
                           const Eigen::VectorXd *DIRECTION, Eigen::VectorXd *FISHER_PRODUCT,
                           const Eigen::Ref<const Eigen::VectorXd> ITEM_WEIGHTS = Eigen::VectorXd(),
                           std::vector<Eigen::MatrixXd> *BLOCK_OUT = nullptr,
                           const std::vector<int> *BLOCK_ID = nullptr,
                           const std::vector<int> *LOCAL_POS = nullptr);

}

#endif
