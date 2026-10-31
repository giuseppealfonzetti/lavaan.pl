# Map unconstrained engine parameters to lavaan's parameter scale.
# @param model `lavaanpl_groups` model.
# @param parameter_vector Engine parameter vector.
# @param nthr Number of thresholds.
transform_parameters <- function(model, parameter_vector, nthr) {
  unlist(
    Map(
      layout_values,
      model$models,
      vector_to_matrices(model, parameter_vector, nthr)
    ),
    use.names = FALSE
  )
}

# Jacobian of `transform_parameters()`, block diagonal over groups.
# @param model `lavaanpl_groups` model.
# @param parameter_vector Engine parameter vector.
# @param nthr Number of thresholds.
transform_jacobian <- function(model, parameter_vector, nthr) {
  cpp_transform_jacobian(parameter_vector, model$models, nthr)
}

# Reorder rows of an engine-scale matrix (or Jacobian) into lavaan's free
# parameter order using the precomputed lavaan_map$idx.
# @param M Matrix with one row per engine parameter.
# @param lavaan_idx Lavaan free index per engine row, 0 if none.
# @param n_lavaan_free Number of lavaan free parameters.
engine_rows_to_lavaan <- function(M, lavaan_idx, n_lavaan_free) {
  out <- matrix(0, n_lavaan_free, ncol(M))
  keep <- lavaan_idx > 0L
  out[lavaan_idx[keep], ] <- M[keep, , drop = FALSE]
  out
}

# Build the d x n_lav pullback matrix P mapping cpp-space derivatives
# (gradients, scores, H, J) to lavaan's free-parameter space.
# @param fit `lavaanpl_internal` fit.
lavaan_jacobian_pullback <- function(fit) {
  map <- fit$lavaan_map
  D_full <- engine_rows_to_lavaan(
    transform_jacobian(fit$model, fit$parameter_vector, fit$data$nthr),
    map$idx,
    map$n_free
  )
  d <- ncol(D_full)
  active <- which(map$idx > 0L)
  if (length(active) != map$n_free) {
    return(NULL)
  }
  inactive <- setdiff(seq_len(d), active)
  if (any(D_full[, inactive, drop = FALSE] != 0)) {
    return(NULL)
  }
  D_inv <- tryCatch(
    solve(D_full[, active, drop = FALSE]),
    error = function(e) NULL
  )
  if (is.null(D_inv)) {
    return(NULL)
  }
  P <- matrix(0, d, map$n_free)
  P[active, ] <- D_inv
  P
}
