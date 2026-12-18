#' @keywords internal
#' @section Main features:
#' * [pmlcfa()]: Confirmatory Factor Analysis by pairwise likelihood.
#' * [pmlsem()]: Structural Equation Models by pairwise likelihood.
#' * [pmlgrowth()]: Latent Growth Curve models by pairwise likelihood.
#' * [lavaan.pl()]: General-purpose `lavaan`-style wrapper.
#'
#' @section Model specifications:
#' Supports ordinal, numeric, and mixed indicators under `"QN"`, `"SA-QN"`, and
#' `"SA"` estimation via [lavaanpl_control()], including:
#' * Multiple groups and linear equality constraints
#' * Observed covariates (`conditional.x = TRUE`), sampling weights, and
#'   cluster-robust standard errors
#' * Missing data (`"listwise"`, `"pairwise"`, and `"available.cases"`)
#'
#' @section Methods for `lavaan.pl` objects:
#' Fitted objects inherit from [lavaan::lavaan-class] (see [lavaan.pl-class]):
#' * Summaries and parameters: [summary()], [parameterEstimates()],
#'   [standardizedSolution()], `coef()`, `vcov()`
#' * Fit assessment and inference: [fitMeasures()], [logLik()], [lavTestLRT()],
#'   `anova()`, [lavScores()], [bootstrapLavaan()]
#' * Inspection and refitting: [lavInspect()], [residuals()], `fitted()`,
#'   `predict()`, [update()]
#' * Optimisation diagnostics: [lavaanpl_diagnostics()], [plot.lavaan.pl()]
#'
#' @aliases lavaan.pl-package
"_PACKAGE"

## usethis namespace: start
#' @importFrom cli cli_abort
#' @importFrom cli cli_inform
#' @importFrom cli cli_warn
#' @importFrom methods as is new setClass setMethod slot<-
#' @importFrom Rcpp sourceCpp
#' @importFrom RcppParallel RcppParallelLibs setThreadOptions
#' @importFrom rlang abort
#' @useDynLib lavaan.pl, .registration = TRUE
## usethis namespace: end
NULL
