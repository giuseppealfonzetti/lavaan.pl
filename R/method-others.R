#' @name coef
#' @rdname lavaan.pl-class
#' @aliases coef,lavaan.pl-method
#' @importFrom lavaan coef
#' @export
setMethod(
  "coef",
  "lavaan.pl",
  function(object, ...) lavaan::coef(as(object, "lavaan"), ...)
)

#' @name vcov
#' @rdname lavaan.pl-class
#' @aliases vcov,lavaan.pl-method
#' @importFrom lavaan vcov
#' @export
setMethod(
  "vcov",
  "lavaan.pl",
  function(object, ...) lavaan::vcov(as(object, "lavaan"), ...)
)

#' @name fitted
#' @rdname lavaan.pl-class
#' @aliases fitted,lavaan.pl-method
#' @importFrom lavaan fitted
#' @export
setMethod(
  "fitted",
  "lavaan.pl",
  function(object, ...) lavaan::fitted(as(object, "lavaan"), ...)
)

#' @name fitted.values
#' @rdname lavaan.pl-class
#' @aliases fitted.values,lavaan.pl-method
#' @importFrom lavaan fitted.values
#' @export
setMethod(
  "fitted.values",
  "lavaan.pl",
  function(object, ...) lavaan::fitted.values(as(object, "lavaan"), ...)
)

#' @name nobs
#' @rdname lavaan.pl-class
#' @aliases nobs,lavaan.pl-method
#' @importFrom lavaan nobs
#' @export
setMethod(
  "nobs",
  "lavaan.pl",
  function(object, ...) lavaan::nobs(as(object, "lavaan"), ...)
)

#' @name predict
#' @rdname lavaan.pl-class
#' @aliases predict,lavaan.pl-method
#' @importFrom lavaan predict
#' @export
setMethod(
  "predict",
  "lavaan.pl",
  function(object, ...) lavaan::predict(as(object, "lavaan"), ...)
)
