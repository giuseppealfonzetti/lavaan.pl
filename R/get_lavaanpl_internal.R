#' Extract the Internal `lavaan.pl` Fit Object
#'
#' Returns the `lavaanpl_internal` list stored inside a fitted
#' [lavaan.pl-class] object, optionally extracting a single named element.
#'
#' @param object An object of class [lavaan.pl-class].
#' @param what Optional character scalar naming an element to extract from the
#'   internal list. If omitted, the entire list is returned.
#'
#' @returns The full `lavaanpl_internal` list, or the requested element when
#'   `what` is supplied.
#'
#' @seealso [lavaan.pl()], [lavaan.pl-class], [lavaanpl_diagnostics()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' names(get_lavaanpl_internal(fit))
#' get_lavaanpl_internal(fit, "method")
#'
#' @export
get_lavaanpl_internal <- function(object, what) {
  if (!inherits(object, "lavaan.pl")) {
    cli_abort(
      "{.arg object} must come from {.fn lavaan.pl}, {.fn pmlcfa}, {.fn pmlsem}, or {.fn pmlgrowth}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  int <- object@external$lavaanpl_internal
  if (missing(what)) {
    return(int)
  }
  if (!is.character(what) || length(what) != 1L || is.na(what)) {
    cli_abort(
      "{.arg what} must be a single character string.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  if (!what %in% names(int)) {
    cli_abort(
      c(
        "Element {.val {what}} not found in the internal list.",
        "i" = "Available: {.val {names(int)}}."
      ),
      class = "lavaanpl_args",
      call = NULL
    )
  }
  int[[what]]
}

# Abort when a post-fit helper gets a `do.fit = FALSE` object.
# @param object A `lavaan.pl` object.
# @param fn Name of the calling function, for the message.
require_fitted <- function(object, fn) {
  if (!isTRUE(object@Options$do.fit)) {
    cli_abort(
      "{.fn {fn}} requires a fitted {.cls lavaan.pl} model (called with {.code do.fit = FALSE}).",
      class = "lavaanpl_not_fitted",
      call = NULL
    )
  }
}

# Return the latest SA state, preferring lazy cached checks.
# @param fit Internal fit list.
current_sto_fit <- function(fit) {
  fit$cache$sto_fit %||% fit$sto_fit
}

# Coerce to `lavaan` with cached SA convergence and optional method synced.
# @param object A `lavaan.pl` object.
# @param show_method Set `optim.method` for display in `show()` and `summary()`.
as_lavaan_synced <- function(object, show_method = FALSE) {
  internal <- get_lavaanpl_internal(object)
  lav <- as(object, "lavaan")
  if (show_method) {
    lav@Options$optim.method <- internal$method
  }
  if (!is.null(internal$cache$sto_fit)) {
    conv <- isTRUE(internal$cache$sto_fit$converged)
    lav@optim$converged <- conv
    lav@Fit@converged <- conv
  }
  lav
}
