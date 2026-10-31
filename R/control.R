#' Control options of the estimation
#'
#' Configure optimization controls for `"QN"`, `"SA-QN"`, or `"SA"`.
#'
#' - `"QN"` (default) runs [ucminf::ucminf()] directly from starting values.
#' - `"SA-QN"` (experimental) runs the SQN burn-in of `"SA"`, and refines to exact optimality with [ucminf::ucminf()].
#' - `"SA"` (experimental) runs the SQN burn-in followed by a Polyak-Ruppert averaging.
#'
#' @param method Estimation method: `"QN"`, `"SA-QN"`, or `"SA"`.
#' @param ... Method-specific control options.
#'   For `"QN"`: `grtol`, `xtol`, `stepmax`, `maxeval`.
#'   For `"SA"`: `pairs_per_iteration`, `alpha`, `burn_epochs`, `sqn_memory`,
#'   `average_epochs`, `decay`, `seed`.
#'   For `"SA-QN"`: `pairs_per_iteration`, `alpha`, `burn_epochs`, `sqn_memory`, `fisher_damping`,
#'   `full_fisher` (`FALSE` starts QN from the burn-in gain instead of the full Fisher inverse),
#'   `seed`, `nstarts`, plus the `"QN"` options.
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
    is_finite_scalar(maxeval) && maxeval >= 1,
    "maxeval",
    "a finite number >= 1"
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
set_sa_control <- function(
  pairs_per_iteration = 16,
  alpha = 0.5,
  burn_epochs = NULL,
  sqn_memory = 15,
  average_epochs = NULL,
  decay = 0.501,
  seed = 123
) {
  check_control(
    is_finite_scalar(pairs_per_iteration) && pairs_per_iteration >= 1,
    "pairs_per_iteration",
    "a finite number >= 1"
  )
  check_control(
    is_finite_scalar(alpha) && alpha > 0,
    "alpha",
    "a positive finite number"
  )
  check_control(
    is.null(burn_epochs) || (is_finite_scalar(burn_epochs) && burn_epochs >= 1),
    "burn_epochs",
    "NULL or a finite number >= 1"
  )
  check_control(
    is_finite_scalar(sqn_memory) &&
      sqn_memory >= 0 &&
      sqn_memory == round(sqn_memory),
    "sqn_memory",
    "a non-negative integer"
  )
  check_control(
    is.null(average_epochs) ||
      (is_finite_scalar(average_epochs) && average_epochs >= 1),
    "average_epochs",
    "NULL or a finite number >= 1"
  )
  check_control(
    is_finite_scalar(decay) && decay > 0.5 && decay < 1,
    "decay",
    "strictly between 0.5 and 1"
  )
  check_control(
    is_finite_scalar(seed) && seed >= 0,
    "seed",
    "a non-negative finite number"
  )
  out <- list(
    pairs_per_iteration = as.integer(pairs_per_iteration),
    alpha = alpha,
    burn_epochs = if (!is.null(burn_epochs)) as.integer(burn_epochs),
    sqn_memory = as.integer(sqn_memory),
    average_epochs = if (!is.null(average_epochs)) as.integer(average_epochs),
    decay = decay,
    seed = as.integer(seed)
  )
  class(out) <- "lavaanpl_sa_control"
  out
}

#' @noRd
set_saqn_control <- function(
  pairs_per_iteration = 16,
  alpha = 0.5,
  burn_epochs = NULL,
  sqn_memory = 15,
  fisher_damping = 1e-4,
  full_fisher = TRUE,
  seed = 123,
  nstarts = 1,
  grtol = 1e-6,
  xtol = 1e-12,
  stepmax = 1,
  maxeval = 500
) {
  check_control(
    is_finite_scalar(fisher_damping) && fisher_damping > 0,
    "fisher_damping",
    "a positive finite number"
  )
  check_control(
    is_finite_scalar(nstarts) && nstarts >= 1,
    "nstarts",
    "a finite number >= 1"
  )
  check_control(
    isTRUE(full_fisher) || isFALSE(full_fisher),
    "full_fisher",
    "TRUE or FALSE"
  )
  burn <- set_sa_control(
    pairs_per_iteration = pairs_per_iteration,
    alpha = alpha,
    burn_epochs = burn_epochs,
    sqn_memory = sqn_memory,
    seed = seed
  )
  burn$average_epochs <- 0L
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
