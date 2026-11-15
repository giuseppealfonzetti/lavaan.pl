#' Pairwise Log-Likelihood for `lavaan.pl` Models
#'
#' Extract the pairwise log-likelihood from a fitted `lavaan.pl` model, with the
#' effective number of parameters \eqn{\mathrm{tr}(H^{-1} J)} stored as its
#' `df` attribute so that [stats::AIC()] and [stats::BIC()] compute composite
#' likelihood information criteria (PL-AIC and PL-BIC).
#'
#' @param object An object of class [lavaan.pl-class].
#' @param ... Currently unused.
#'
#' @returns An object of class `"logLik"` with attributes `df` (effective number
#'   of parameters) and `nobs` (sample size).
#'
#' @seealso [fitMeasures()], [lavTestLRT()], [lavaan.pl-class]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' logLik(fit)
#' AIC(fit)
#' BIC(fit)
#'
#' @name logLik
#' @rdname logLik
#' @aliases logLik,lavaan.pl-method
#' @importFrom lavaan logLik
#' @export
setMethod("logLik", "lavaan.pl", function(object, ...) {
  require_fitted(object, "logLik")
  fit <- check_sa(get_lavaanpl_internal(object))
  vars <- compute_var(fit)
  structure(
    object@loglik$loglik,
    df = sum(vars$inv_h * t(vars$J)),
    nobs = fit$data$n,
    class = "logLik"
  )
})
