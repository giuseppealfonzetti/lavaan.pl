#' Class for Representing a Fitted `lavaan.pl` Model
#'
#' An S4 class extending [lavaan::lavaan-class] for latent variable models
#' fitted by pairwise likelihood with [lavaan.pl()], [pmlcfa()], [pmlsem()],
#' or [pmlgrowth()].
#'
#' @slot external A list containing `lavaanpl_internal`, the internal fit object
#'   (including cached variance matrices `vars` and pairwise likelihood ratio
#'   test results `plrt`).
#'
#' @param object An object of class `lavaan.pl`.
#' @param ... Further arguments passed to the corresponding \pkg{lavaan} method.
#' @returns As the corresponding \pkg{lavaan} method.
#' @seealso [lavaan::lavaan-class], [lavaan.pl()], [summary()],
#'   [parameterEstimates()], [fitMeasures()], [logLik()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' fit
#' coef(fit)
#' vcov(fit)
#' fitted(fit)
#'
#' @name lavaan.pl-class
#' @rdname lavaan.pl-class
#' @importClassesFrom lavaan lavaan
#' @export
setClass("lavaan.pl", contains = "lavaan")
