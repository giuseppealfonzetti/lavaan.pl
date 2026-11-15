#' Casewise pairwise log-likelihood scores
#'
#' Computes casewise scores (gradients per observation) using the `lavaan.pl`
#' C++ engine when `object` is a `lavaan.pl` fit, or delegates to
#' [lavaan::lavScores()] otherwise.
#'
#' @param object A fitted model of class `lavaan.pl` or `lavaan`.
#' @param ... Additional arguments. For `lavaan.pl` fits, accepts `lavaan`'s
#'   `scaling` (only `FALSE`), `ignore_constraints`, `remove_duplicated`, and
#'   `remove_empty_cases`, in snake or dotted case. With equality constraints,
#'   full scores (`remove_duplicated = FALSE`) need `ignore_constraints = TRUE`.
#'   Non-`lavaan.pl` objects are forwarded untouched to [lavaan::lavScores()].
#' @return A matrix of casewise scores in `lavaan`'s free-parameter order, with rows in the original case order across groups.
#' @seealso [lavaan::lavScores()], [lavaan.pl()]
#' @export
lavScores <- function(object, ...) {
  if (!inherits(object, "lavaan.pl")) {
    return(lavaan::lavScores(object, ...))
  }
  require_fitted(object, "lavScores")
  dots <- list(...)
  names(dots) <- chartr(".", "_", names(dots))
  known <- c(
    "scaling",
    "ignore_constraints",
    "remove_duplicated",
    "remove_empty_cases"
  )
  extra <- names(list(...))[!names(dots) %in% known]
  if (length(extra)) {
    unsupported("Unsupported {.fn lavScores} argument{?s}: {.arg {extra}}.")
  }
  if (isTRUE(dots$scaling)) {
    unsupported(
      "{.code scaling = TRUE} is not currently supported in {.fn lavScores} for {.cls lavaan.pl} objects."
    )
  }
  R <- object@Model@ceq.JAC
  simple <- all(object@Model@ceq.rhs == 0) &&
    all(rowSums(R != 0) == 2) &&
    all(R[R != 0] %in% c(-1, 1))
  reduce <- nrow(R) > 0L && simple && (dots$remove_duplicated %||% TRUE)
  if (nrow(R) > 0L && !reduce && !isTRUE(dots$ignore_constraints)) {
    unsupported(
      "With these equality constraints, {.fn lavScores} for {.cls lavaan.pl} objects needs {.code ignore_constraints = TRUE}."
    )
  }
  state <- check_sa(get_lavaanpl_internal(object))
  P <- lavaan_jacobian_pullback(state)
  if (is.null(P)) {
    unsupported(
      "{.fn lavScores} is not available: the map from engine to {.pkg lavaan} parameters cannot be inverted at these estimates."
    )
  }
  slices <- group_param_slices(state$model, state$data$nthr)
  scores <- with_rcpp_threads(
    state$cores,
    cpp_scores(state$parameter_vector, state$model$models, state$cpp_inputs)
  )
  out <- matrix(
    NA,
    sum(unlist(object@Data@norig)),
    ncol(P),
    dimnames = list(NULL, state$lavaan_map$names)
  )
  for (g in seq_along(scores)) {
    out[object@Data@case.idx[[g]], ] <- scores[[g]] %*%
      P[slices[[g]], , drop = FALSE]
  }
  if (dots$remove_empty_cases %||% TRUE) {
    empty <- unlist(Map(
      function(mp, idx) idx[mp$empty.idx],
      object@Data@Mp,
      object@Data@case.idx
    ))
    if (length(empty)) out <- out[-empty, , drop = FALSE]
  }
  if (reduce) {
    K <- diag(ncol(R))
    for (i in seq_len(nrow(R))) K[R[i, ] == -1, R[i, ] == 1] <- 1
    out <- out %*% K[, colSums(R) >= 0, drop = FALSE]
  }
  out
}
