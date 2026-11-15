#' Model Residuals for `lavaan.pl` Models
#'
#' Extract residuals from a fitted `lavaan.pl` model by delegating to
#' \pkg{lavaan}'s [stats::residuals()] method (see [lavaan::lavaan-class]).
#' Requires sample statistics (i.e., the model must not have been fitted with
#' `samplestats = FALSE`).
#'
#' @param object An object of class [lavaan.pl-class].
#' @param ... Additional arguments passed to \pkg{lavaan}'s `residuals()`
#'   method, such as `type = "cor"`.
#'
#' @returns As \pkg{lavaan}'s `residuals()` method.
#'
#' @seealso [lavaan.pl-class], [fitMeasures()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' residuals(fit, type = "cor")
#'
#' @name residuals
#' @rdname residuals
#' @aliases residuals,lavaan.pl-method resid,lavaan.pl-method
#' @importFrom lavaan residuals resid
#' @export
setMethod("residuals", "lavaan.pl", function(object, ...) {
  if (!has_sample_stats(object)) {
    unsupported(
      c(
        "{.fn residuals} requires sample statistics.",
        "i" = "Refit without {.code samplestats = FALSE}."
      )
    )
  }
  lavaan::residuals(as(object, "lavaan"), ...)
})

#' @rdname residuals
#' @export
setMethod("resid", "lavaan.pl", function(object, ...) residuals(object, ...))
