#' Control options of the estimation
#'
#' Configure optimization controls for `"QN"`, `"SA-QN"`, or `"SA"`.
#'
#' - `"QN"` (default) runs [ucminf::ucminf()] directly from starting values.
#' - `"SA-QN"` (experimental) runs the burn-in phases of `"SA"` (warm-up and SQN), then refines to exact optimality with [ucminf::ucminf()].
#' - `"SA"` (experimental) runs warm-up and SQN burn-in, then frozen-gain Polyak-Ruppert averaging with batch-means stopping.
#'
#' @param method Estimation method: `"QN"`, `"SA-QN"`, or `"SA"`.
#' @param ... Method-specific control options.
#'   For `"QN"`: `grtol`, `xtol`, `stepmax`, `maxeval`.
#'   For `"SA"`: `pairs_per_iteration`, `alpha`, `burn_iterations` (overrides
#'   `burn_units`), `average_iterations` (fixes averaging length and overrides
#'   `max_average_units`), `tol`, `sqn_memory`, `decay`, `seed`, `burn_units`,
#'   `max_average_units`, `max_burn_step`.
#'   For `"SA-QN"`: `pairs_per_iteration`, `alpha`, `burn_iterations` (overrides
#'   `burn_units`), `sqn_memory`, `fisher_damping`, `full_fisher` (`FALSE`
#'   starts QN from the burn-in gain instead of the full Fisher inverse),
#'   `seed`, `nstarts`, `burn_units` (`NULL` caps automatic burn-in at 10
#'   passes), `max_burn_step`, plus the `"QN"` options.
#' @return A control object to be passed to [lavaan.pl()] via `control`.
#' @seealso [lavaan.pl()], [lavaanpl_diagnostics()], [ucminf::ucminf()]
#' @examples
#' fit <- pmlcfa(
#'   "eta =~ y1 + y2 + y3 + y4 + y5",
#'   LSAT,
#'   std.lv = TRUE,
#'   control = lavaanpl_control("QN", maxeval = 200)
#' )
#' @export
lavaanpl_control <- function(method = c("QN", "SA-QN", "SA"), ...) {
  method <- match.arg(method)
  switch(
    method,
    `SA-QN` = set_saqn_control(...),
    SA = set_sa_control(...),
    QN = set_qn_control(...)
  )
}

#' @noRd
set_qn_control <- function(
  grtol = 1e-6,
  xtol = 1e-12,
  stepmax = 1,
  maxeval = 500
) {
  positive <- "a positive finite number"
  check_control(is_finite_scalar(grtol) && grtol > 0, "grtol", positive)
  check_control(is_finite_scalar(xtol) && xtol > 0, "xtol", positive)
  check_control(is_finite_scalar(stepmax) && stepmax > 0, "stepmax", positive)
  check_control(
    is_int_scalar(maxeval, min = 1L),
    "maxeval",
    "a positive integer"
  )
  out <- list(
    grtol = grtol,
    xtol = xtol,
    stepmax = stepmax,
    maxeval = as.integer(maxeval)
  )
  class(out) <- "lavaanpl_qn_control"
  out
}

#' @noRd
validate_burnin_control <- function(
  pairs_per_iteration,
  alpha,
  burn_iterations,
  sqn_memory,
  seed,
  burn_units,
  max_burn_step,
  allow_null_burn_units = FALSE
) {
  check_control(
    is_int_scalar(pairs_per_iteration, min = 1L),
    "pairs_per_iteration",
    "a positive integer"
  )
  check_control(
    is_finite_scalar(alpha) && alpha > 0 && alpha < 1,
    "alpha",
    "strictly between 0 and 1"
  )
  check_control(
    is.null(burn_iterations) || is_int_scalar(burn_iterations, min = 1L),
    "burn_iterations",
    "NULL or a positive integer"
  )
  check_control(
    (allow_null_burn_units && is.null(burn_units)) ||
      is_int_scalar(burn_units, min = 1L),
    "burn_units",
    if (allow_null_burn_units) {
      "NULL or a positive integer"
    } else {
      "a positive integer"
    }
  )
  check_control(
    is_finite_scalar(max_burn_step) && max_burn_step > 0,
    "max_burn_step",
    "a positive finite number"
  )
  check_control(
    is_int_scalar(sqn_memory, min = 0L),
    "sqn_memory",
    "a non-negative integer"
  )
  check_control(
    is_int_scalar(seed, min = 0L),
    "seed",
    "a non-negative integer"
  )
  list(
    pairs_per_iteration = as.integer(pairs_per_iteration),
    alpha = alpha,
    burn_iterations = if (!is.null(burn_iterations)) {
      as.integer(burn_iterations)
    },
    sqn_memory = as.integer(sqn_memory),
    seed = as.integer(seed),
    burn_units = if (!is.null(burn_units)) as.integer(burn_units),
    max_burn_step = max_burn_step
  )
}

default_burn_units <- 8L

#' @noRd
set_sa_control <- function(
  pairs_per_iteration = 16,
  alpha = 0.2,
  burn_iterations = NULL,
  average_iterations = NULL,
  tol = 0.75,
  sqn_memory = 10,
  decay = 0.51,
  seed = 123,
  burn_units = default_burn_units,
  max_average_units = 352,
  max_burn_step = 1
) {
  burn <- validate_burnin_control(
    pairs_per_iteration = pairs_per_iteration,
    alpha = alpha,
    burn_iterations = burn_iterations,
    sqn_memory = sqn_memory,
    seed = seed,
    burn_units = burn_units,
    max_burn_step = max_burn_step
  )
  check_control(
    is.null(average_iterations) || is_int_scalar(average_iterations, min = 1L),
    "average_iterations",
    "NULL or a positive integer"
  )
  check_control(
    is_int_scalar(max_average_units, min = 1L),
    "max_average_units",
    "a positive integer"
  )
  check_control(
    is_finite_scalar(tol) && tol > 0,
    "tol",
    "a positive finite number"
  )
  check_control(
    is_finite_scalar(decay) && decay > 0.5 && decay < 1,
    "decay",
    "strictly between 0.5 and 1"
  )
  out <- list(
    pairs_per_iteration = burn$pairs_per_iteration,
    alpha = burn$alpha,
    burn_iterations = burn$burn_iterations,
    average_iterations = if (!is.null(average_iterations)) {
      as.integer(average_iterations)
    },
    tol = tol,
    sqn_memory = burn$sqn_memory,
    decay = decay,
    seed = burn$seed,
    burn_units = burn$burn_units,
    max_average_units = as.integer(max_average_units),
    max_burn_step = burn$max_burn_step
  )
  class(out) <- "lavaanpl_sa_control"
  out
}

#' @noRd
set_saqn_control <- function(
  pairs_per_iteration = 16,
  alpha = 0.2,
  burn_iterations = NULL,
  sqn_memory = 10,
  fisher_damping = 1e-4,
  full_fisher = TRUE,
  seed = 123,
  nstarts = 1,
  grtol = 1e-6,
  xtol = 1e-12,
  stepmax = 1,
  maxeval = 500,
  burn_units = NULL,
  max_burn_step = 1
) {
  burn <- validate_burnin_control(
    pairs_per_iteration = pairs_per_iteration,
    alpha = alpha,
    burn_iterations = burn_iterations,
    sqn_memory = sqn_memory,
    seed = seed,
    burn_units = burn_units,
    max_burn_step = max_burn_step,
    allow_null_burn_units = TRUE
  )
  check_control(
    is_finite_scalar(fisher_damping) && fisher_damping > 0,
    "fisher_damping",
    "a positive finite number"
  )
  check_control(
    is_int_scalar(nstarts, min = 1L),
    "nstarts",
    "a positive integer"
  )
  check_control(
    isTRUE(full_fisher) || isFALSE(full_fisher),
    "full_fisher",
    "TRUE or FALSE"
  )
  out <- c(
    burn,
    list(fisher_damping = fisher_damping, full_fisher = full_fisher),
    set_qn_control(
      grtol = grtol,
      xtol = xtol,
      stepmax = stepmax,
      maxeval = maxeval
    ),
    list(nstarts = as.integer(nstarts))
  )
  class(out) <- c(
    "lavaanpl_saqn_control",
    "lavaanpl_qn_control",
    "lavaanpl_sa_control"
  )
  out
}

# method of a control object ("SA-QN", "SA", or "QN").
control_method <- function(control) {
  if (inherits(control, "lavaanpl_saqn_control")) {
    return("SA-QN")
  }
  if (inherits(control, "lavaanpl_sa_control")) "SA" else "QN"
}
