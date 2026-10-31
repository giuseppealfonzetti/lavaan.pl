# Pairwise log-likelihood, gradient, and sandwich information evaluators.

# Evaluate pairwise log-likelihood (order = 0L) or log-likelihood + gradient
# (order = 1L).
# @param vector Parameter vector.
# @param obj Fit or covariate standardisation, with `model` and `cpp_inputs`.
# @param order 0L for the value, 1L to add the gradient.
eval_pl <- function(vector, obj, order = 0L) {
  cpp_pl(vector, obj$model$models, obj$cpp_inputs, order)
}

# Evaluate per-group pairwise log-likelihood contributions for a fitted object.
# @param fit `lavaanpl_internal` fit.
eval_group_logl <- function(fit) {
  with_rcpp_threads(
    fit$cores,
    eval_pl(fit$parameter_vector, fit)$pl_group
  )
}

# Evaluate observed information H, variability J, gradient, and (for SA)
# pair-level score variance.
# @param vector Parameter vector.
# @param obj Fit, with `model` and `cpp_inputs`.
# @param sa Also return the pair-level score variance.
eval_sandwich <- function(vector, obj, sa = FALSE) {
  cpp_sandwich(vector, obj$model$models, obj$cpp_inputs, sa)
}
