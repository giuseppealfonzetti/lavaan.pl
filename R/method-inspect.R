# Engine-computed information, hessian, or gradient, or NULL to delegate to lavaan.
# @param object `lavaan.pl` object.
# @param what Quantity requested.
# @param add_labels Add parameter names.
# @param add_class Add lavaan's print class.
engine_inspect_matrix <- function(object, what, add_labels, add_class) {
  if (!is.character(what) || length(what) != 1L) return(NULL)
  key <- chartr("_", ".", tolower(what))
  if (startsWith(key, "vcov") && identical(object@Options$se, "none")) {
    unsupported("{.val {what}} is not available if {.code se = \"none\"}.")
  }
  if (!isTRUE(object@Options$do.fit)) return(NULL)
  if (key %in% c("information.expected", "inverted.information.expected")) {
    unsupported(
      "Expected information ({.val {what}}) is not supported for {.cls lavaan.pl} objects."
    )
  }
  # keys the engine computes
  first_order <- key %in% c("information.first.order", "first.order")
  inverted <- key %in%
    c("inverted.information", "inverted.information.observed")
  if (
    !first_order &&
      !inverted &&
      !key %in% c("information", "information.observed", "hessian", "gradient")
  ) {
    return(NULL)
  }
  state <- get_lavaanpl_internal(object)
  map <- state$lavaan_map

  # gradient pulled back to lavaan's free parameters
  if (key == "gradient") {
    P <- lavaan_jacobian_pullback(state)
    if (is.null(P)) return(NULL)
    g_eng <- with_rcpp_threads(
      state$cores,
      eval_pl(state$parameter_vector, state, order = 1L)
    )$gradient
    grad <- as.vector(-crossprod(P, g_eng))
    if (add_labels) names(grad) <- map$names
    if (add_class) class(grad) <- c("lavaan.vector", "numeric")
    return(grad)
  }

  # inverse through tr_jacob, the rest via the full-space H or J
  state <- check_sa(state)
  if (inverted) {
    vars <- compute_var(state)
    D <- engine_rows_to_lavaan(vars$tr_jacob, map$idx, map$n_free)
    mat <- D %*% vars$inv_h %*% t(D)
  } else {
    P <- lavaan_jacobian_pullback(state)
    if (is.null(P)) return(NULL)
    vars <- tryCatch(compute_var(state), lavaanpl_not_pd = function(e) NULL)
    if (!is.null(vars)) {
      full_mat <- if (first_order) vars$J_full else vars$H_full
    } else {
      hj <- with_rcpp_threads(
        state$cores,
        eval_sandwich(state$parameter_vector, state, sa = FALSE)
      )
      full_mat <- if (first_order) hj$J else hj$H
    }
    mat <- crossprod(P, full_mat %*% P)
    if (key == "hessian") mat <- mat * state$data$n
  }
  mat <- 0.5 * (mat + t(mat))
  if (add_labels) dimnames(mat) <- list(map$names, map$names)
  if (add_class) class(mat) <- c("lavaan.matrix.symmetric", "matrix")
  mat
}

dispatch_inspect <- function(
  object,
  what,
  add_labels,
  add_class,
  missing_labels,
  missing_class,
  dots,
  fallback
) {
  resolve_flag <- function(val, is_missing, snake, dot) {
    if (dot %in% names(dots)) {
      if (!is_missing) {
        cli_abort(
          "Specify only one of {.arg {snake}} or {.arg {dot}}.",
          class = "lavaanpl_args",
          call = NULL
        )
      }
      val <- dots[[dot]]
      dots[[dot]] <<- NULL
    }
    val
  }
  add_labels <- resolve_flag(
    add_labels,
    missing_labels,
    "add_labels",
    "add.labels"
  )
  add_class <- resolve_flag(
    add_class,
    missing_class,
    "add_class",
    "add.class"
  )
  engine_inspect_matrix(object, what, add_labels, add_class) %||%
    do.call(
      fallback,
      c(
        list(
          as_lavaan_synced(object),
          what = what,
          add_labels = add_labels,
          add_class = add_class
        ),
        dots
      ),
      quote = TRUE
    )
}

#' Inspect `lavaan.pl` Model Information
#'
#' Extract internal matrices and quantities from a fitted `lavaan.pl` model via
#' [lavaan::lavInspect()], [lavaan::lavTech()], or [lavaan::inspect()].
#' Information matrices (`"information"`, `"information.observed"`,
#' `"information.first.order"`, `"inverted.information"`, `"hessian"`),
#' and `"gradient"` are computed directly by the `lavaan.pl` engine.
#' All other quantities delegate to \pkg{lavaan}.
#'
#' @param object An object of class [lavaan.pl-class].
#' @param what Character string specifying the quantity to extract.
#' @param add_labels Add parameter names, as in lavaan.
#' @param add_class Add lavaan's print class, as in lavaan.
#' @param ... Additional arguments passed to [lavaan::lavInspect()],
#'   [lavaan::lavTech()], or [lavaan::inspect()].
#'
#' @returns The requested matrix, list, or vector.
#'
#' @seealso [lavaan::lavInspect()], [lavaan::lavTech()], [lavaan::inspect()],
#'   [lavaan.pl-class]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' lavaan::lavInspect(fit, "est")
#' lavaan::lavInspect(fit, "information.observed")
#'
#' @name lavInspect
#' @rdname lavInspect
#' @aliases lavTech
#' @importFrom lavaan lavInspect lavTech
#' @export lavInspect lavTech
#' @exportS3Method lavaan::lavInspect
lavInspect.lavaan.pl <- function(
  object,
  what = "free",
  add_labels = TRUE,
  add_class = TRUE,
  ...
) {
  dispatch_inspect(
    object,
    what,
    add_labels,
    add_class,
    missing(add_labels),
    missing(add_class),
    list(...),
    lavaan::lavInspect
  )
}

#' @rdname lavInspect
#' @exportS3Method lavaan::lavTech
lavTech.lavaan.pl <- function(
  object,
  what = "free",
  add_labels = FALSE,
  add_class = FALSE,
  ...
) {
  dispatch_inspect(
    object,
    what,
    add_labels,
    add_class,
    missing(add_labels),
    missing(add_class),
    list(...),
    lavaan::lavTech
  )
}

#' @rdname lavInspect
#' @exportS3Method lavaan::inspect
inspect.lavaan.pl <- function(object, what = "free", ...) {
  engine_inspect_matrix(object, what, TRUE, TRUE) %||%
    lavaan::inspect(as_lavaan_synced(object), what = what, ...)
}
