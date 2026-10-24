#ifndef MODEL_H
#define MODEL_H

#include <RcppEigen.h>

namespace model {

// Latent correlation parameterization, none for uncorrelated factors.
enum class LatCov { none, lkj, direct };

// Item categories and pair layout of one group.
struct Items {
  int p = 0;
  int npairs = 0;
  int nthr = 0;
  int ncell = 0;
  int nnum = 0;
  // categories (1 for numeric), first threshold, position among numeric items
  Eigen::VectorXi cat, tau_offset, numeric_index;
  // items of each pair and its first cell in the tables
  std::vector<int> pair_k, pair_l, cell_offset;
  Items() = default;
  // Layout from the categories.
  // @param CAT Categories per item, 1 for numeric.
  explicit Items(const Eigen::Ref<const Eigen::VectorXd> CAT);
};

// Offset of each parameter block in the extended vector.
struct Blocks {
  int lambda = 0;
  int corr = 0;
  int logsd = 0;
  int beta = 0;
  int rescov = 0;
  int nu = 0;
  int alpha = 0;
  int scale = 0;
  int gamma = 0;
  int kappa = 0;
};

// One group's model layout. Fixed values, free entries and their positions.
struct Structure {
  Items items;
  // sizes and free parameters per block
  int p = 0, q = 0, nx = 0, nthr = 0, d = 0, d_user = 0, nimplied = 0;
  int nload = 0, ncorr = 0, nvar = 0, nreg = 0, nres = 0;
  int nint = 0, nmean = 0, nscale = 0, ngam = 0, nkap = 0;
  Blocks first;
  // flags
  LatCov latcov = LatCov::none;
  bool standardised = false;
  bool has_beta = false;
  bool has_rescov = false;
  // items with a residual variance instead of a scale
  std::vector<bool> rsd;
  // model matrices from R, NaN marks a free entry, log-sds and log-scales
  Eigen::MatrixXd lambda, beta, theta, gamma, kappa;
  Eigen::VectorXd logsd, nu, alpha, logscale;
  // free entries and their positions in the extended vector
  std::vector<std::vector<int>> lambda_index, lambda_factor, kappa_index, kappa_covariate;
  std::vector<int> corr_row, corr_col, logsd_factor, beta_row, beta_col;
  std::vector<int> nu_index, alpha_factor, scale_index, gamma_factor, gamma_covariate;
  // implied variances and the map between extended and user vectors
  std::vector<int> implied_item, implied_slot, user_index, ext_to_user;
  // positions of the free residual covariances
  Eigen::MatrixXi rescov_index;
  // Layout from the group's model alone. Its Items are empty.
  // @param MODEL Group `lavaanpl_model`.
  // @param NTHR Number of thresholds.
  Structure(const Rcpp::List &MODEL, const int NTHR);
  // Layout with the group's items, slopes padded to the data covariates.
  // @param MODEL Group `lavaanpl_model`.
  // @param DATA Group data list from cpp_inputs().
  Structure(const Rcpp::List &MODEL, const Rcpp::List &DATA);
};

// Model matrices and derived quantities at one parameter vector.
struct Matrices {
  const Structure &structure;
  // item and latent vectors
  Eigen::VectorXd tau, sd, alpha, mu, common_var, residual_var, scale, tau_std, location;
  Eigen::VectorXd user_vector;
  // lkj factor, latent covariance and loadings through the regressions
  Eigen::MatrixXd lkj_z, lkj_w, lkj_cumw, chol, dchol, psi, ib_inv, lambda_ib_inv;
  Eigen::MatrixXd lambda_ib_inv_psi, scaled_lambda_ib_inv, chol_scaled_lambda;
  // residual covariances, slopes and derivatives
  Eigen::MatrixXd theta, gamma, pi, pi_std, implied_jacobian;
  std::vector<Eigen::MatrixXd> lambda_jacobian;
  // Matrices at the user parameters.
  // @param PARAMETER_VECTOR User parameters of the group.
  // @param STRUCTURE Group layout.
  Matrices(const Eigen::Ref<const Eigen::VectorXd> PARAMETER_VECTOR, const Structure &STRUCTURE);
  // Residual covariance of items K and L.
  // @param K Item.
  // @param L Item.
  double rescov(const int K, const int L) const { return structure.has_rescov ? theta(K, L) : 0.0; }
  // Map rows over the extended vector to the user vector.
  // @param M Rows over the extended vector.
  Eigen::MatrixXd to_user(const Eigen::Ref<const Eigen::MatrixXd> M) const;
  // Map both sides of a symmetric matrix to the user vector.
  // @param M Symmetric matrix over the extended vector.
  Eigen::MatrixXd to_user_symmetric(const Eigen::Ref<const Eigen::MatrixXd> M) const;
  // Map a user direction to the extended vector.
  // @param V Direction over the user vector.
  Eigen::VectorXd from_user(const Eigen::Ref<const Eigen::VectorXd> V) const;
  // Map the diagonal of a matrix to the user vector.
  // @param D Diagonal over the extended vector.
  Eigen::VectorXd to_user_diagonal(const Eigen::Ref<const Eigen::VectorXd> D) const;
  // Map a Hessian to the user vector, with the implied-variance curvature.
  // @param H Hessian over the extended vector.
  // @param G Gradient over the extended vector.
  Eigen::MatrixXd hessian_to_user(const Eigen::Ref<const Eigen::MatrixXd> H, const Eigen::Ref<const Eigen::VectorXd> G) const;
};

// Layouts of all groups.
struct Groups {
  std::vector<Structure> structure;
  // first parameter and first pair of each group
  std::vector<int> parameter_offset, pair_offset;
  // totals over groups
  int ngroups = 0, d = 0, npairs = 0;
  double n = 0.0;
  // Layouts from the model and data lists.
  // @param MODEL `lavaanpl_model` per group.
  // @param DATA Data list per group.
  Groups(const Rcpp::List &MODEL, const Rcpp::List &DATA);
  // Layouts from the model list alone, no data.
  // @param MODEL `lavaanpl_model` per group.
  // @param NTHR Number of thresholds.
  Groups(const Rcpp::List &MODEL, const int NTHR);
  // Matrices of every group.
  // @param PARAMETER_VECTOR User parameters of all groups.
  std::vector<Matrices> matrices(const Eigen::Ref<const Eigen::VectorXd> PARAMETER_VECTOR) const;
};

}

#endif
