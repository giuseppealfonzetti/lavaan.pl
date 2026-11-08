# Pairwise likelihood optimisers (QN, SA-QN, SA) and convergence checks.

# Fit by ucminf, after an SA burn-in per seed for SA-QN.
# @param fit Internal fit with `init`.
# @param std Covariate standardisation from `standardise_covariates()`.
# @param verbose Print progress messages.
fit_with_qn <- function(fit, std, verbose) {
  lc <- fit$lincon
  control <- fit$control
  saqn <- fit$method == "SA-QN"
  x0 <- std$to(fit$init)
  nstarts <- if (saqn) control$nstarts else 1L
  values <- numeric(nstarts)
  pl0 <- if (saqn) eval_pl(x0, std)$pl
  # suggest the burn-in gain for big models.
  if (saqn && !isFALSE(control$full_fisher) && fit$dims$npar > 2000) {
    cli_inform(
      c(
        "The full Fisher inverse over {fit$dims$npar} free parameters can be slow.",
        "i" = "{.code lavaanpl_control(\"SA-QN\", full_fisher = FALSE)} starts QN from the burn-in gain instead."
      ),
      .frequency = "regularly",
      .frequency_id = "lavaanpl_full_fisher"
    )
  }

  # one burn-in and QN run per seed; keep the best.
  for (s in seq_len(nstarts)) {
    start <- x0
    qn_control <- control[c("grtol", "xtol", "stepmax", "maxeval")]
    if (saqn) {
      if (verbose) {
        cli_inform("Burn-in via pairwise stochastic approximation...")
      }
      burn_control <- replace(control, "seed", control$seed + s - 1L)
      burn <- run_sa(x0, std, lc, burn_control, verbose)
      start <- burn$parameter_vector
      # QN starts from x0 when the burn-in went uphill.
      pl_burn <- eval_pl(start, std)$pl
      if (!is.finite(pl_burn) || pl_burn < pl0) {
        start <- x0
      }
      if (length(burn$invh) > 0) {
        qn_control$invhessian.lt <- burn$invh[lower.tri(
          burn$invh,
          diag = TRUE
        )]
      }
    }
    if (verbose) {
      cli_inform("Optimising with ucminf...")
    }
    opt <- run_ucminf_tracked(
      start[lc$free_idx],
      qn_control,
      fit,
      std
    )
    values[s] <- opt$value
    if (s == 1L || opt$value < fit$num_fit$value) {
      fit$num_fit <- opt
      if (saqn) {
        fit$sto_fit <- burn[setdiff(
          names(burn),
          c("parameter_vector", "last_iterate", "burn_in_iterate", "invh")
        )]
        fit$sto_fit$path$parameter_vector <- lapply(
          burn$path$parameter_vector,
          std$from
        )
      }
    }
  }
  # back to raw covariates; one convergence verdict.
  if (saqn) {
    fit$sto_fit$logl_by_start <- -values * fit$data$n
  }
  fit$parameter_vector <- std$from(expand_free_vector(lc, fit$num_fit$par))
  fit$num_fit$par <- fit$parameter_vector[lc$free_idx]
  fit$num_fit$converged <- is.finite(fit$num_fit$value) &&
    isTRUE(fit$num_fit$info[["maxgradient"]] < fit$dx_tol)

  # warnings: seeds that disagree, gradient not small.
  ends <- values[is.finite(values)]
  spread <- if (length(ends) > 1L) fit$data$n * diff(range(ends)) else 0
  if (spread > 1e-3) {
    cli_warn(
      c(
        "The {nstarts} burn-in seeds led to pairwise log-likelihoods up to {signif(spread, 3)} apart.",
        "i" = "The pairwise likelihood may have several optima; the highest is returned."
      ),
      class = "lavaanpl_convergence"
    )
  }
  if (!fit$num_fit$converged) {
    maxgrad <- signif(fit$num_fit$info[["maxgradient"]], 3)
    cli_warn(
      c(
        "ucminf stopped with a gradient of {maxgrad} per observation.",
        "i" = "The estimates may not be at an optimum."
      ),
      class = "lavaanpl_convergence"
    )
  }
  fit
}

# Run ucminf on the free parameters, recording the path of improvements.
# @param start_free Starting free parameters.
# @param control ucminf control list.
# @param fit Internal fit.
# @param std Covariate standardisation from `standardise_covariates()`.
run_ucminf_tracked <- function(start_free, control, fit, std) {
  lc <- fit$lincon
  n <- fit$data$n
  evals <- 0L
  best <- Inf
  trail <- list()
  cache <- list()

  # objective and gradient, Inf outside the parameter space
  evaluate <- function(x) {
    if (identical(x, cache$x)) {
      return(cache)
    }
    res <- eval_pl(expand_free_vector(lc, x), std, order = 1L)
    val <- -res$pl / n
    g <- -project_gradient(lc, res$gradient) / n
    ok <- is.finite(val) && all(is.finite(g))
    cache <<- list(
      x = x + 0,
      val = if (ok) val else Inf,
      grad = if (ok) g else numeric(length(x))
    )
    cache
  }

  # objective, recording each improvement
  fn <- function(x) {
    val <- evaluate(x)$val
    evals <<- evals + 1L
    if (val < best) {
      best <<- val
      trail[[length(trail) + 1L]] <<- list(
        epoch = evals,
        vector = expand_free_vector(lc, x + 0),
        nll = val
      )
    }
    val
  }

  # gradient
  gr <- function(x) {
    evaluate(x)$grad
  }

  opt <- ucminf::ucminf(start_free, fn, gr, hessian = 0, control = control)
  opt$path <- list(
    epoch = vapply(trail, function(item) item$epoch, integer(1)),
    parameter_vector = lapply(trail, function(item) std$from(item$vector)),
    nll = vapply(trail, function(item) item$nll, numeric(1))
  )
  opt
}

# Fit by SA with Polyak-Ruppert averaging, then check it.
# @param fit Internal fit with `init`.
# @param std Covariate standardisation from `standardise_covariates()`.
# @param verbose Print progress messages.
# @param check Run the convergence check now.
fit_with_sa <- function(fit, std, verbose, check) {
  if (verbose) {
    cli_inform("Optimising via pairwise stochastic approximation...")
  }
  opt <- run_sa(
    std$to(fit$init),
    std,
    fit$lincon,
    fit$control,
    verbose
  )
  opt[c("parameter_vector", "last_iterate", "burn_in_iterate")] <- lapply(
    opt[c("parameter_vector", "last_iterate", "burn_in_iterate")],
    std$from
  )
  opt$path$parameter_vector <- lapply(opt$path$parameter_vector, std$from)
  if (opt$skipped_averaging > 0) {
    cli_warn(
      "{opt$skipped_averaging} SA iterations of the averaged phase were skipped because no feasible step was found.",
      class = "lavaanpl_convergence"
    )
  }
  opt$converged <- opt$skipped_averaging == 0 &&
    all(is.finite(opt$parameter_vector))
  fit$sto_fit <- opt[setdiff(names(opt), c("parameter_vector", "invh"))]
  fit$parameter_vector <- opt$parameter_vector
  check_sa(fit, check)
}

# Call the C++ stochastic approximation routine.
# @param start Parameter vector to start from.
# @param obj Fit or covariate standardisation, with `model` and `cpp_inputs`.
# @param lincon Linear constraints from `lincon()`.
# @param control SA or SA-QN control list.
# @param verbose Print progress.
run_sa <- function(start, obj, lincon, control, verbose) {
  saqn <- control_method(control) == "SA-QN"
  compute_fisher <- saqn && !isFALSE(control$full_fisher)
  cpp_sa(
    START = start[lincon$free_idx],
    K = if (isTRUE(lincon$is_identity)) matrix(0, 0, 0) else lincon$K,
    C = lincon$c,
    MODEL = obj$model$models,
    DATA = obj$cpp_inputs,
    PAIRS_PER_ITERATION = control$pairs_per_iteration,
    ALPHA = control$alpha,
    BURN_EPOCHS = control$burn_epochs %||% -1L,
    SQN_MEMORY = as.integer(control$sqn_memory),
    AVERAGE_EPOCHS = control$average_epochs %||% -1L,
    DECAY = control$decay,
    COMPUTE_FISHER_INVERSE = compute_fisher,
    QN_INVERSE = saqn,
    FISHER_DAMPING = if (saqn) control$fisher_damping else 1e-4,
    SEED = control$seed,
    VERBOSE = verbose
  )
}

# End-of-run check of the stochastic approximation (computes observed
# information and distance from the optimum when inference is TRUE).
# @param fit Internal fit.
# @param inference FALSE defers the check.
check_sa <- function(fit, inference = TRUE) {
  if (fit$method != "SA" || isTRUE(fit$sto_fit$check$done)) {
    return(fit)
  }
  # a lazy check already run on this object.
  if (!is.null(fit$cache$sto_fit)) {
    fit$sto_fit <- fit$cache$sto_fit
    fit$vars <- fit$cache$vars
    return(fit)
  }
  fit$sto_fit$check <- list(
    done = FALSE,
    pd = NA,
    distance = NA,
    noise = NA,
    z_max = NA,
    z_crit = NA,
    biased = NA
  )
  if (!inference) {
    return(fit)
  }
  vars <- tryCatch(compute_var(fit), lavaanpl_not_pd = function(e) NULL)
  if (is.null(vars)) {
    fit$sto_fit$check[c("done", "pd")] <- list(TRUE, FALSE)
    fit$sto_fit$converged <- FALSE
    if (is.environment(fit$cache)) {
      fit$cache$sto_fit <- fit$sto_fit
    }
    cli_warn(
      c(
        "The observed information is not positive definite at the SA estimate, which is not an optimum of the pairwise likelihood.",
        "i" = "Use {.code lavaanpl_control(\"QN\")} or other starting values."
      ),
      class = "lavaanpl_convergence"
    )
    return(fit)
  }
  # distance from the optimum against optimisation noise.
  se <- vars$se
  opt_se <- sqrt(pmax(vars$optimisation_noise, 0))
  distance <- max(vars$distance)
  noise <- if (any(se > 0)) max((opt_se / se)[se > 0]) else 0
  z_crit <- stats::qnorm(1 - 0.001 / (2 * max(1L, fit$dims$npar)))
  z_max <- max(ifelse(
    opt_se > 1e-12,
    vars$step / opt_se,
    ifelse(se > 0, vars$step / se, 0)
  ))
  biased <- (z_max > z_crit && distance > 1e-2) ||
    (noise <= 1e-12 && distance > 1)
  fit$sto_fit$check <- list(
    done = TRUE,
    pd = TRUE,
    distance = distance,
    noise = noise,
    z_max = z_max,
    z_crit = z_crit,
    biased = biased
  )
  if (biased) {
    fit$sto_fit$converged <- FALSE
    cli_warn(
      c(
        "The SA estimate is {signif(distance, 3)} SEs from the pairwise likelihood optimum (z = {signif(z_max, 3)} vs threshold {signif(z_crit, 3)}).",
        "x" = "This is more than the optimisation noise explains.",
        "i" = "Use other starting values or {.code lavaanpl_control(\"QN\")}."
      ),
      class = "lavaanpl_convergence"
    )
  } else if (distance > 1) {
    cli_warn(
      c(
        "The SA estimate is {signif(distance, 3)} SEs from the pairwise likelihood optimum on its worst parameter.",
        "i" = "This reflects optimisation noise, which the standard errors account for.",
        "i" = "For more precision, increase {.arg average_epochs} or use {.code lavaanpl_control(\"QN\")}; see {.fn lavaanpl_diagnostics}."
      ),
      class = "lavaanpl_convergence"
    )
  }
  fit$vars <- vars
  if (is.environment(fit$cache)) {
    fit$cache$sto_fit <- fit$sto_fit
  }
  fit
}
