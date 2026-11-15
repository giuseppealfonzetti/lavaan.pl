#' @name anova
#' @rdname lavTestLRT
#' @aliases anova,lavaan.pl-method
#' @importFrom lavaan anova
#' @export
setMethod("anova", "lavaan.pl", function(object, ...) {
  dots <- list(...)
  if ("model_names" %in% chartr(".", "_", names(dots))) {
    return(lavTestLRT(object, ...))
  }
  lavTestLRT(
    object,
    ...,
    model_names = call_model_names(
      match.call(expand.dots = FALSE),
      vapply(dots, inherits, logical(1), "lavaan")
    )
  )
})
