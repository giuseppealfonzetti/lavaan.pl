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
  if (saqn && control$full_fisher && fit$dims$npar > 2000) {
    cli_inform(
      c(
        "The full Fisher inverse over {fit$dims$npar} free parameters can be slow.",
        "i" = "{.code lavaanpl_control(\"SA-QN\", full_fisher = FALSE)} starts QN from the burn-in gain instead."
      ),
      .frequency = "regularly",
      .frequency_id = "lavaanpl_full_fisher"
    )
  }

  # one burn-in and QN run per seed, keeping the best.
  for (s in seq_len(nstarts)) {
    start <- x0
    burn_in_used <- TRUE
    qn_control <- control[c("grtol", "xtol", "stepmax", "maxeval")]
    if (saqn) {
      if (verbose) {
        cli_inform("Burn-in via pairwise stochastic approximation...")
      }
      seed_s <- as.numeric(control$seed) + s - 1
      if (seed_s > .Machine$integer.max) {
        seed_s <- seed_s %% .Machine$integer.max
      }
      burn_control <- replace(control, "seed", as.integer(seed_s))
      burn <- run_sa(x0, std, lc, burn_control, verbose)
      start <- burn$parameter_vector
      # QN starts from x0 (without burn-in inverse) when burn-in went uphill.
      pl_burn <- eval_pl(start, std)$pl
      if (!is.finite(pl_burn) || (is.finite(pl0) && pl_burn < pl0)) {
        start <- x0
        burn_in_used <- FALSE
      } else if (length(burn$invh) > 0) {
        qn_control$invhessian.lt <- burn$invh[lower.tri(
          burn$invh,
          diag = TRUE
        )]
      }
    }
    if (verbose) {
      cli_inform("Optimising with ucminf...")
    }
    qn_start <- Sys.time()
    opt <- run_ucminf_tracked(
      start[lc$free_idx],
      qn_control,
      fit,
      std
    )
    opt$rtime <- as.numeric(difftime(Sys.time(), qn_start, units = "secs"))
    values[s] <- opt$value
    keep <- s == 1L ||
      (is.finite(opt$value) &&
        (!is.finite(fit$num_fit$value) || opt$value < fit$num_fit$value))
    if (keep) {
      fit$num_fit <- opt
      if (saqn) {
        fit$sto_fit <- burn[setdiff(names(burn), c("parameter_vector", "invh"))]
        fit$sto_fit$burn_in_used <- burn_in_used
        fit$sto_fit$path$parameter_vector <- lapply(
          burn$path$parameter_vector,
          std$from
        )
      }
    }
  }
  # back to raw covariates and one convergence verdict.
  if (saqn) {
    fit$sto_fit$logl_by_start <- -values * fit$data$n
  }
  fit$parameter_vector <- std$from(expand_free_vector(lc, fit$num_fit$par))
  fit$num_fit$par <- fit$parameter_vector[lc$free_idx]
  fit$num_fit$converged <- is.finite(fit$num_fit$value) &&
    isTRUE(fit$num_fit$info[["maxgradient"]] < fit$dx_tol)

  # warn if seeds disagree or gradient is not small.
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
# @param numderiv Use numerical Hessian in `check_sa()`.
fit_with_sa <- function(fit, std, verbose, check, numderiv = FALSE) {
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
  opt$parameter_vector <- std$from(opt$parameter_vector)
  opt$path$parameter_vector <- lapply(opt$path$parameter_vector, std$from)
  if (opt$skipped_averaging > 0) {
    cli_warn(
      "{opt$skipped_averaging} SA iterations in the averaging phase were skipped because no feasible step was found.",
      class = "lavaanpl_convergence"
    )
  }
  if (isTRUE(opt$batch_means$capped)) {
    bm <- opt$batch_means
    if (is.na(bm$ratio) || bm$batches < 4L) {
      detail <- "before enough batch-means batches were formed"
      hint <- "Raise {.arg max_average_units}, set {.arg average_iterations}, or use {.code lavaanpl_control(\"QN\")}."
    } else if (bm$ratio <= bm$tol) {
      cause <- if (opt$skipped_averaging > 0) {
        "because skipped steps prevented stopping"
      } else {
        "while a batch merge was pending"
      }
      detail <- paste0(
        "with batch-means ratio ",
        signif(bm$ratio, 3),
        " <= {.arg tol} = ",
        signif(bm$tol, 3),
        " ",
        cause
      )
      hint <- "Raise {.arg max_average_units}, set {.arg average_iterations}, or use {.code lavaanpl_control(\"QN\")}."
    } else {
      detail <- paste0(
        "with batch-means ratio ",
        signif(bm$ratio, 3),
        " above {.arg tol} = ",
        signif(bm$tol, 3)
      )
      hint <- "For more precision, raise {.arg max_average_units}, set {.arg average_iterations}, or use {.code lavaanpl_control(\"QN\")}."
    }
    cli_warn(
      c(
        paste0(
          "SA reached the averaging iteration cap ({opt$averaged} iterations) ",
          detail,
          "."
        ),
        "i" = hint
      ),
      class = "lavaanpl_convergence"
    )
  }
  opt$converged <- opt$skipped_averaging == 0 &&
    all(is.finite(opt$parameter_vector))
  fit$sto_fit <- opt[setdiff(names(opt), c("parameter_vector", "invh"))]
  fit$parameter_vector <- opt$parameter_vector
  check_sa(fit, check, numderiv = numderiv)
}

# Call the C++ stochastic approximation routine.
# @param start Parameter vector to start from.
# @param obj Fit or covariate standardisation, with `model` and `cpp_inputs`.
# @param lincon Linear constraints from `lincon()`.
# @param control SA or SA-QN control list.
# @param verbose Print progress.
run_sa <- function(start, obj, lincon, control, verbose) {
  saqn <- control_method(control) == "SA-QN"
  cfg <- list(
    pairs_per_iteration = control$pairs_per_iteration,
    alpha = control$alpha,
    burn_iterations = control$burn_iterations,
    burn_units = control$burn_units %||% default_burn_units,
    cap_burn_passes = saqn && is.null(control$burn_units),
    max_burn_step = control$max_burn_step,
    sqn_memory = control$sqn_memory,
    qn_inverse = saqn,
    compute_fisher_inverse = saqn && control$full_fisher,
    seed = control$seed,
    verbose = verbose
  )
  if (saqn) {
    cfg$fisher_damping <- control$fisher_damping
  } else {
    cfg$average_iterations <- control$average_iterations
    cfg$max_average_units <- control$max_average_units
    cfg$tol <- control$tol
    cfg$decay <- control$decay
  }
  cpp_sa(
    START = start[lincon$free_idx],
    K = if (isTRUE(lincon$is_identity)) matrix(0, 0, 0) else lincon$K,
    C = lincon$c,
    MODEL = obj$model$models,
    DATA = obj$cpp_inputs,
    CONFIG = cfg
  )
}

# Emit convergence warnings for a completed SA check.
# @param chk Check list from `check_sa()`.
warn_sa_check <- function(chk) {
  if (chk$biased) {
    if (chk$noise <= 1e-12) {
      cli_warn(
        c(
          "The SA estimate is {signif(chk$distance, 3)} SEs from the pairwise likelihood optimum with zero pair-sampling noise.",
          "x" = "This reflects remaining optimisation bias.",
          "i" = "Use more iterations, other starting values, or {.code lavaanpl_control(\"QN\")}."
        ),
        class = "lavaanpl_convergence"
      )
    } else {
      cli_warn(
        c(
          "The SA estimate is {signif(chk$distance, 3)} SEs from the pairwise likelihood optimum (z = {signif(chk$z_max, 3)} vs threshold {signif(chk$z_crit, 3)}).",
          "x" = "This is more than the optimisation noise explains.",
          "i" = "Use other starting values or {.code lavaanpl_control(\"QN\")}."
        ),
        class = "lavaanpl_convergence"
      )
    }
  } else if (chk$distance > 1) {
    cli_warn(
      c(
        "The SA estimate is {signif(chk$distance, 3)} SEs from the pairwise likelihood optimum on its worst parameter.",
        "i" = "This reflects optimisation noise, which sandwich standard errors account for.",
        "i" = "For more precision, lower {.arg tol}, set {.arg average_iterations}, or use {.code lavaanpl_control(\"QN\")}; see {.fn lavaanpl_diagnostics}."
      ),
      class = "lavaanpl_convergence"
    )
  }
}

# End-of-run check of the stochastic approximation (computes observed
# information and distance from the optimum when inference is TRUE).
# @param fit Internal fit.
# @param inference FALSE defers the check.
# @param numderiv Use numerical Hessian in `compute_var()`.
check_sa <- function(fit, inference = TRUE, numderiv = FALSE) {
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
  vars <- tryCatch(
    compute_var(fit, numderiv = numderiv),
    lavaanpl_not_pd = function(e) NULL
  )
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
  # distance from the optimum against optimisation noise (on free parameters).
  idx <- fit$lincon$free_idx
  se <- vars$se[idx]
  step <- vars$step[idx]
  dist_vec <- vars$distance[idx]
  opt_se <- sqrt(pmax(vars$optimisation_noise[idx], 0))
  distance <- if (length(idx) > 0L) max(dist_vec) else 0
  noise <- if (any(se > 0)) max((opt_se / se)[se > 0]) else 0
  z_crit <- stats::qnorm(1 - 0.001 / (2 * max(1L, fit$dims$npar)))
  if (noise <= 1e-12) {
    z_max <- if (distance > 1e-12) Inf else 0
    biased <- distance > 1
  } else {
    z <- ifelse(opt_se > 1e-12, step / opt_se, ifelse(step > 1e-12, Inf, 0))
    z_max <- max(z)
    biased <- any(z > z_crit & dist_vec > 1e-2)
  }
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
  }
  warn_sa_check(fit$sto_fit$check)
  fit$vars <- vars
  if (is.environment(fit$cache)) {
    fit$cache$sto_fit <- fit$sto_fit
  }
  fit
}
