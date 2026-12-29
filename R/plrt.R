# Pairwise likelihood ratio test against h1 (nested) or against the saturated
# and independence baseline models when h1 is NULL.
# @param obj Internal fit.
# @param vars Variance components from `compute_var()`.
# @param h1 Larger internal fit obj is nested in, or NULL.
compute_plrt <- function(obj, vars = compute_var(obj), h1 = NULL) {
  start_time <- Sys.time()
  out <- with_rcpp_threads(obj$cores, {
    if (is.null(h1)) {
      plrt_fit(obj, vars)
    } else {
      list(model = plrt_nested(obj, h1))
    }
  })
  out$rtime <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  out
}

# Mean- and variance-adjusted PLRT statistic, effective df, scaling factor, and
# p-value from the first two moments (e, v).
# @param stat Statistic per group.
# @param df Degrees of freedom.
# @param e First moment of the statistic.
# @param v Second moment term of the statistic.
plrt_adjust <- function(stat, df, e, v) {
  c1 <- e / (v / 2)
  total <- sum(stat)
  df_scaled <- e^2 / (v / 2)
  out <- list(
    stat = total,
    stat.group = stat,
    df = df,
    stat.scaled = c1 * total,
    df.scaled = df_scaled,
    scaling.factor = 1 / c1,
    pvalue.scaled = NA
  )
  # keep saturated model unscaled as in lavaan, undefined if moments not positive
  if (df == 0) {
    out$stat.scaled <- total
    out$df.scaled <- 0
    out$scaling.factor <- NA
  } else if (isTRUE(e > 0 && v > 0)) {
    out$pvalue.scaled <- stats::pchisq(
      c1 * total,
      df_scaled,
      lower.tail = FALSE
    )
  } else {
    cli_warn(
      paste(
        "Adjusted PLRT undefined: its variance or scaling factor is not",
        "positive (small sample or misfit)."
      ),
      class = "lavaanpl_convergence"
    )
    out[c("stat.scaled", "df.scaled", "scaling.factor")] <- NA
  }
  out
}

# Map one group's h0 matrices onto h1's identification.
# @param par Group matrices of h0.
# @param target_model Group model of h1.
# @param n_thr_per_item Thresholds per item.
# @param n_covariates Number of covariates.
embed_group_parameters <- function(
  par,
  target_model,
  n_thr_per_item,
  n_covariates
) {
  q <- ncol(par$lambda)
  stopifnot(q == ncol(target_model$lambda))
  ib <- inv_ib(par)
  total_loadings <- par$lambda %*% ib
  # zero covariate effects when h0 has none.
  if (is.null(par$gamma) && n_covariates > 0) {
    par$gamma <- matrix(0, q, n_covariates)
    par$kappa <- matrix(0, nrow(par$lambda), n_covariates)
  }
  unit_target <- all(target_model$nu %in% 0) &&
    all(target_model$alpha %in% 0) &&
    all(item_scales(target_model) %in% 1)
  # rescale to unit item means and scales, or absorb latent means into nu.
  if (unit_target) {
    residual_cov <- par$theta
    is_theta <- target_model$parameterization == "theta"
    item_scale <- if (is_theta) {
      1 / sqrt(diag(residual_cov))
    } else if (is.null(par$delta)) {
      1 /
        sqrt(
          rowSums((total_loadings %*% par$psi) * total_loadings) +
            diag(residual_cov)
        )
    } else {
      par$delta
    }
    item_mean <- as.vector(par$nu + total_loadings %*% par$alpha)
    par$tau <- rep(item_scale, n_thr_per_item) *
      (par$tau - rep(item_mean, n_thr_per_item))
    par$lambda <- item_scale * par$lambda
    if (n_covariates > 0) {
      par$kappa <- item_scale * par$kappa
    }
    par$theta <- item_scale *
      residual_cov *
      rep(item_scale, each = length(item_scale))
    par$nu[] <- 0
    par$alpha[] <- 0
    if (!is_theta) {
      diag(par$theta) <- 0
      par$delta <- rep(1, length(item_scale))
    }
  } else if (!anyNA(target_model$alpha)) {
    par$nu <- as.vector(
      par$nu + total_loadings %*% (par$alpha - target_model$alpha)
    )
    par$alpha <- target_model$alpha
  }
  # fold regressions into psi and rescale factors to h1's markers or variances
  if (all(target_model$beta %in% 0)) {
    implied_psi <- ib %*% par$psi %*% t(ib)
    markers <- cbind(
      apply(
        !is.na(target_model$lambda) & target_model$lambda != 0,
        2,
        match,
        x = TRUE
      ),
      seq_len(q)
    )
    factor_scale <- ifelse(
      !is.na(diag(target_model$psi)),
      sqrt(diag(implied_psi) / diag(target_model$psi)),
      ifelse(
        is.na(markers[, 1]),
        1,
        target_model$lambda[markers] / par$lambda[markers]
      )
    )
    par$lambda <- par$lambda %*% diag(factor_scale, q)
    par$psi <- implied_psi / tcrossprod(factor_scale)
    par$alpha <- par$alpha / factor_scale
    if (n_covariates > 0) par$gamma <- (ib %*% par$gamma) / factor_scale
  }
  par
}

# Nested pairwise likelihood ratio test for obj nested inside h1.
# @param obj Smaller internal fit.
# @param h1 Larger internal fit.
plrt_nested <- function(obj, h1) {
  stopifnot(inherits(h1, "lavaanpl_internal"))
  # nesting error
  not_nested <- function(hint = NULL) {
    cli_abort(
      c("{.arg obj} is not nested in {.arg h1}.", i = hint),
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  # same groups, same data and fewer parameters.
  if (!identical(obj$data$group, h1$data$group)) {
    not_nested(
      "Refit the pooled model by group with {.code group.equal = \"all\"}."
    )
  }
  fields <- c("freq", "Y", "X", "ufreq", "weights", "cluster")
  if (
    !identical(obj$data[fields], h1$data[fields]) ||
      h1$dims$npar <= obj$dims$npar
  ) {
    not_nested()
  }
  # pairwise log-likelihood of a fit at a vector
  pl <- function(fit, parameter_vector) {
    eval_pl(parameter_vector, fit)$pl
  }
  lc0 <- obj$lincon
  lc1 <- h1$lincon
  n_thr_per_item <- obj$data$cat - 1
  n_covariates <- ncol(obj$data$X)
  # h0 free parameters to h1 free parameters
  embed_into_h1 <- function(free_x) {
    group_pars <- vector_to_matrices(
      obj$model,
      expand_free_vector(lc0, free_x),
      obj$data$nthr
    )
    embedded <- Map(
      embed_group_parameters,
      group_pars,
      h1$model$models,
      MoreArgs = list(
        n_thr_per_item = n_thr_per_item,
        n_covariates = n_covariates
      )
    )
    matrices_to_vector(h1$model, embedded)[lc1$free_idx]
  }
  # h0's optimum embedded in h1 must give the same pl.
  free0 <- obj$parameter_vector[lc0$free_idx]
  pl0 <- pl(obj, obj$parameter_vector)
  vector1 <- tryCatch(
    expand_free_vector(lc1, embed_into_h1(free0)),
    error = function(e) NULL
  )
  if (
    is.null(vector1) || !isTRUE(abs(pl(h1, vector1) - pl0) <= 1e-8 * abs(pl0))
  ) {
    not_nested(
      "Or it lies on the boundary of {.arg h1}'s parameter space (for example a factor correlation of 1), where the PLRT is not valid."
    )
  }
  # moments from h1's H and J and the embedding Jacobian.
  N <- numDeriv::jacobian(embed_into_h1, free0)
  HJ <- eval_sandwich(vector1, h1)
  Hf <- project_symmetric(lc1, HJ$H)
  Jf <- project_symmetric(lc1, HJ$J)
  M <- Jf %*% (solve(Hf) - N %*% solve(crossprod(N, Hf %*% N), t(N)))
  plrt_adjust(
    stat = 2 * (pl(h1, h1$parameter_vector) - pl0),
    df = h1$dims$npar - obj$dims$npar,
    e = sum(diag(M)),
    v = 2 * sum(M * t(M))
  )
}

# Overall PLRT of obj and its independence baseline against the saturated model.
# @param obj Internal fit.
# @param vars Variance components from `compute_var()`.
plrt_fit <- function(obj, vars) {
  data <- obj$data
  n <- data$n
  nx <- ncol(data$X)
  numeric_items <- which(data$cat == 1)
  nnum <- length(numeric_items)
  nthr <- sum(data$cat - 1) + data$p * nx + 2 * nnum
  P <- data$pairs / data$ngroups
  inputs <- obj$cpp_inputs
  # saturated pl of group g
  sat <- function(g, tau, rho, order, traces = FALSE, full = FALSE) {
    cpp_saturated(tau, rho, inputs[[g]], order, FALSE, traces, full)
  }
  # damped Newton on tau, and on rho when free_rho
  newton <- function(g, tau, rho, free_rho, what) {
    o <- sat(g, tau, rho, 2)
    for (iter in seq_len(100)) {
      grad <- if (free_rho) o$gradient else o$gradient[1:nthr]
      if (max(abs(grad)) / n < 1e-8) {
        break
      }
      gt <- o$gradient[1:nthr]
      if (free_rho) {
        gr <- o$gradient[-(1:nthr)]
        dt <- as.vector(solve(o$hschur, gt - o$htr %*% (gr / o$hrr)))
        dr <- as.vector(gr - crossprod(o$htr, dt)) / o$hrr
      } else {
        dt <- as.vector(solve(o$htt, gt))
        dr <- 0
      }
      step <- 1
      repeat {
        if (all(abs(rho + step * dr) < 1)) {
          o_try <- sat(g, tau + step * dt, rho + step * dr, 0)
          if (isTRUE(o_try$ll >= o$ll - 1e-12 * abs(o$ll))) break
        }
        step <- step / 2
        if (step < 1e-10) {
          cli_abort(
            "{what} model fit failed.",
            class = "lavaanpl_convergence",
            call = NULL
          )
        }
      }
      tau <- tau + step * dt
      rho <- rho + step * dr
      o <- sat(g, tau, rho, 2)
    }
    list(tau = tau, rho = rho, o = o, iter = iter)
  }

  # per-group independence and saturated fits.
  Y <- data$Y
  v <- (rowSums(!is.na(Y)) - 1 + data$uweights) *
    (if (length(data$weights)) data$weights else 1)
  fits <- lapply(seq_len(data$ngroups), function(g) {
    rows <- data$group == g - 1
    # independence starting values from marginal thresholds, numeric means, and scales
    tau_ind <- unlist(lapply(seq_len(data$p), function(j) {
      marginal_thresholds(Y[rows, j], v[rows], data$cat[j])
    }))
    moments <- vapply(
      numeric_items,
      function(j) weighted_moments(Y[rows, j], v[rows]),
      numeric(2)
    )
    tau_ind <- c(
      tau_ind,
      rep(0, data$p * nx),
      -moments[1, ] / moments[2, ],
      1 / moments[2, ]
    )
    if (nx > 0 || nnum > 0) {
      tau_ind <- newton(g, tau_ind, rep(0, P), FALSE, "Independence")$tau
    }
    # saturated fit from the pairwise correlations.
    R <- suppressWarnings(stats::cor(Y[rows, ], use = "pairwise"))
    rho <- R[upper.tri(R)]
    rho[!is.finite(rho)] <- 0
    rho <- pmin(pmax(rho, -0.95), 0.95)
    fit <- newton(g, tau_ind, rho, TRUE, "Saturated")
    if (max(abs(fit$o$gradient)) / n >= 1e-8) {
      cli_warn(
        "Saturated model fit did not converge.",
        class = "lavaanpl_convergence"
      )
    }
    list(
      tau = fit$tau,
      rho = fit$rho,
      ll = fit$o$ll,
      iter = fit$iter,
      tau_ind = tau_ind
    )
  })
  tau_ind <- unlist(lapply(fits, function(x) x$tau_ind))
  ll_sat <- vapply(fits, function(x) x$ll, numeric(1))

  # pl and moment terms at tau and rho, with delta adding the model correction
  sat_terms <- function(tau, rho, delta = NULL, full = FALSE) {
    out <- list(ll = numeric(0), e = 0, v = 0, dad = 0)
    for (g in seq_len(data$ngroups)) {
      it <- (g - 1) * nthr + seq_len(nthr)
      ir <- (g - 1) * P + seq_len(P)
      s <- sat(g, tau[it], rho[ir], 2, TRUE, full)
      htt <- s$htt / n
      htr <- s$htr / n
      d <- s$hrr / n
      out$ll <- c(out$ll, s$ll)
      out$e <- out$e + s$traces[1]
      out$v <- out$v + 2 * s$traces[2]
      if (!is.null(delta) && full) {
        Dt <- delta$tau[it, , drop = FALSE]
        Dr <- delta$rho[ir, , drop = FALSE]
        ht <- crossprod(Dt, htr %*% Dr)
        out$dad <- out$dad +
          crossprod(Dt, htt %*% Dt) +
          ht +
          t(ht) +
          crossprod(Dr, Dr * d)
      } else if (!is.null(delta)) {
        Dr <- delta[ir, , drop = FALSE]
        hd <- htr %*% Dr
        out$dad <- out$dad +
          crossprod(Dr, Dr * d) -
          crossprod(hd, solve(htt, hd))
      }
    }
    out
  }

  # use correlation-only terms when tau is free and all items are ordinal
  lc <- obj$lincon
  r <- cpp_reduced_form(obj$parameter_vector, obj$model$models, inputs)
  jac <- project_jacobian(lc, r$jacobian)
  inv_h <- vars$inv_h
  tpos <- which(obj$blocks == "tau")
  if (nx == 0 && nnum == 0 && all(tpos %in% lc$free_idx)) {
    psi <- which(!(lc$free_idx %in% tpos))
    G <- (inv_h %*% vars$J %*% inv_h)[psi, psi, drop = FALSE]
    P0 <- solve(inv_h[psi, psi, drop = FALSE], G)
    tz <- sat_terms(r$tau, r$rho, jac[, psi, drop = FALSE])
    cv <- sum((tz$dad %*% G) * t(P0))
  } else {
    P0 <- inv_h %*% vars$J
    tau_jac <- project_jacobian(lc, r$tau_jacobian)
    tz <- sat_terms(r$tau, r$rho, list(tau = tau_jac, rho = jac), full = TRUE)
    cv <- sum((tz$dad %*% P0) * t(P0 %*% inv_h))
  }
  model <- plrt_adjust(
    stat = 2 * (ll_sat - tz$ll),
    df = obj$dims$tau +
      data$ngroups * (data$p * nx + 2 * nnum) +
      data$pairs -
      obj$dims$npar,
    e = tz$e - sum(diag(P0)),
    v = tz$v + 2 * sum(P0 * t(P0)) - 4 * cv
  )

  # baseline test.
  tb <- sat_terms(tau_ind, rep(0, data$pairs))
  baseline <- plrt_adjust(
    stat = 2 * (ll_sat - tb$ll),
    df = data$pairs,
    e = tb$e,
    v = tb$v
  )

  list(
    model = model,
    baseline = baseline,
    saturated = list(
      tau = unlist(lapply(fits, function(x) x$tau)),
      rho = unlist(lapply(fits, function(x) x$rho)),
      logl = sum(ll_sat),
      logl.group = ll_sat,
      iterations = max(vapply(fits, function(x) x$iter, numeric(1)))
    ),
    independence = list(tau = tau_ind, logl = sum(tb$ll))
  )
}
