#' Standardized Solution
#'
#' Extract the standardized solution from a fitted `lavaan.pl` model, delegating
#' to [lavaan::standardizedSolution()] with the standard errors computed by
#' `lavaan.pl`. If lavaan is attached after lavaan.pl, lavaan's version masks
#' this one and drops the pairwise standard errors; attach lavaan.pl last or call
#' `lavaan.pl::standardizedSolution()`.
#'
#' @param object A fitted model of class [lavaan.pl-class] or `lavaan`.
#' @param ... Further arguments passed to [lavaan::standardizedSolution()].
#'
#' @returns The output of [lavaan::standardizedSolution()], with the standard
#'   errors of a `lavaan.pl` object.
#'
#' @seealso [lavaan::standardizedSolution()], [parameterEstimates()],
#'   [summary()]
#'
#' @export
standardizedSolution <- function(object, ...) {
  lavaan::standardizedSolution(
    if (inherits(object, "lavaan.pl")) as(object, "lavaan") else object,
    ...
  )
}

#' @rdname standardizedSolution
#' @export
standardizedsolution <- standardizedSolution

#' @rdname standardizedSolution
#' @export
standardisedSolution <- standardizedSolution

#' @rdname standardizedSolution
#' @export
standardisedsolution <- standardizedSolution
