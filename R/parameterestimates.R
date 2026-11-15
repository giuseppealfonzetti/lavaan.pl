#' Parameter estimates
#'
#' If lavaan is attached after lavaan.pl, lavaan's version masks this one and
#' drops the pairwise standard errors; attach lavaan.pl last or call
#' `lavaan.pl::parameterEstimates()`.
#'
#' @param object A fitted model of class `lavaan`.
#' @param ... Further arguments for [lavaan::parameterEstimates()].
#' @return The output of [lavaan::parameterEstimates()], with the standard errors of a `lavaan.pl` object.
#' @seealso [lavaan::parameterEstimates()]
#' @export
parameterEstimates <- function(object, ...) {
  lavaan::parameterEstimates(
    if (inherits(object, "lavaan.pl")) as(object, "lavaan") else object,
    ...
  )
}

#' @rdname parameterEstimates
#' @export
parameterestimates <- parameterEstimates

#' @rdname parameterEstimates
#' @export
lavParameterEstimates <- parameterEstimates
