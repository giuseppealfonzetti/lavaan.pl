# Initial parameter values, constraint projection, and LKJ warm start.

# Starting vector for the optimiser from defaults or user values, made feasible.
# @param fit Unfitted internal fit from `fit_lavaanpl()`.
# @param start Optional user starting vector.
# @param verbose Print progress messages.
prepare_initial_values <- function(fit, start, verbose) {
  data <- fit$data
  model <- fit$model
  init <- start
  if (is.null(init)) {
    # data-driven defaults, group by group.
    w <- if (length(data$weights)) data$weights else rep(1, data$n)
    init <- unlist(lapply(seq_along(model$models), function(g) {
      group_start_values(g, model$models[[g]], data, w)
    }))
  } else if (verbose) {
    cli_inform("Initialised at user-supplied values.")
  }
  stopifnot(
    is.numeric(init),
    length(init) == length(parameter_blocks(model, data$nthr)),
    all(is.finite(init))
  )
  if (is.null(start)) {
    init <- shrink_initial_variance(fit, init)
  } else if (implied_variance(model, init, data$nthr) > 1) {
    cli_warn(
      "Negative error variances implied by init parameters.",
      class = "lavaanpl_convergence"
    )
  }
  # warm start direct latent covariances from an LKJ fit
  direct <- vapply(model$models, function(x) x$latcov == "direct", logical(1))
  no_implied <- all(is.na(unlist(lapply(model$models, function(x) x$implied))))
  if (
    fit$method == "QN" &&
      any(direct) &&
      no_implied &&
      is_psi_pd(model, init, data$nthr)
  ) {
    init <- warm_start_direct_with_lkj(fit, init)
  }
  expand_free_vector(fit$lincon, init[fit$lincon$free_idx])
}

# Default starting values for one group.
# @param g Group number.
# @param m Group model.
# @param data `lavaanpl_data` object.
# @param w Case weights.
group_start_values <- function(g, m, data, w) {
  rows <- data$group == g - 1
  y_rows <- data$Y[rows, , drop = FALSE]
  w_rows <- w[rows]
  block <- parameter_blocks(m, data$nthr)
  layout <- parameter_layout(m, data$nthr)
  th <- rep(0, length(block))

  # thresholds from weighted marginal proportions, fixed ones kept.
  tau_offsets <- cumsum(c(0L, data$cat[-data$p] - 1L))
  th[block == "tau"] <- unlist(lapply(seq_len(data$p), function(j) {
    k <- data$cat[j] - 1L
    raw_t <- marginal_thresholds(y_rows[, j], w_rows, data$cat[j])
    fix_t <- if (is.null(m$tau)) {
      rep(NA, k)
    } else {
      m$tau[tau_offsets[j] + seq_len(k)]
    }
    interpolate_fixed_thresholds(raw_t, fix_t)
  }))

  th[block == "beta"] <- 0.25
  # weighted means and sds of numeric items.
  centre <- rep(0, data$p)
  spread <- rep(1, data$p)
  for (j in which(data$numeric)) {
    mo <- weighted_moments(y_rows[, j], w_rows)
    centre[j] <- mo[1]
    spread[j] <- mo[2]
  }
  load_init <- signed_loadings(y_rows, m, spread)
  th[block == "lambda"] <- load_init$loadings[layout$lambda]
  th[block == "logsd"] <- log(load_init$sd[layout$logsd])

  # latent means from numeric indicators, intercepts as the remainder.
  alpha <- ifelse(is.na(m$alpha), 0, m$alpha)
  nu <- centre
  for (h in which(is.na(m$alpha))) {
    ind <- which(data$numeric & (is.na(m$lambda[, h]) | m$lambda[, h] != 0))
    if (length(ind) > 0L) {
      alpha[h] <- mean(centre[ind])
      nu[ind] <- centre[ind] - alpha[h]
    }
  }
  th[block == "alpha"] <- alpha[layout$alpha]
  th[block == "nu"] <- nu[layout$nu]
  th[block == "scale"][m$numeric[layout$scale]] <- log(spread[
    m$numeric & layout$scale
  ])

  # rescale thresholds by total item variance under theta parameterization
  if (m$parameterization == "theta") {
    par <- vector_to_matrices(m, th, data$nthr)
    L <- par$lambda %*% inv_ib(par)
    lv_var <- rowSums((L %*% par$psi) * L)
    th[block == "tau"] <- th[block == "tau"] *
      rep(sqrt(lv_var + diag(par$theta)), data$cat - 1)
  }
  th
}

# Thresholds from the weighted marginal proportions of one item.
# @param y Item responses.
# @param w Case weights.
# @param ncat Number of categories.
marginal_thresholds <- function(y, w, ncat) {
  if (ncat == 1) {
    return(numeric(0))
  }
  pj <- vapply(seq_len(ncat) - 1, function(a) sum(w[y %in% a]), numeric(1))
  stats::qnorm(pmin(pmax(cumsum(pj)[-ncat] / sum(pj), 1e-12), 1 - 1e-12))
}

# Weighted mean and sd of one numeric item, missing values dropped.
# @param y Item responses.
# @param w Case weights.
weighted_moments <- function(y, w) {
  seen <- !is.na(y)
  centre <- stats::weighted.mean(y[seen], w[seen])
  c(centre, sqrt(stats::weighted.mean((y[seen] - centre)^2, w[seen])))
}

# Fill free thresholds around fixed ones, keeping the order.
# @param raw_t Thresholds from the marginal proportions.
# @param fix_t Fixed thresholds, NA where free.
interpolate_fixed_thresholds <- function(raw_t, fix_t) {
  fixed_idx <- which(!is.na(fix_t))
  if (length(fixed_idx) == 0L) {
    return(raw_t)
  }
  out <- fix_t
  k <- length(raw_t)
  first <- fixed_idx[1L]
  if (first > 1L) {
    out[seq_len(first - 1L)] <- fix_t[first] - rev(seq_len(first - 1L)) * 0.5
  }
  if (length(fixed_idx) > 1L) {
    for (m in seq_len(length(fixed_idx) - 1L)) {
      a <- fixed_idx[m]
      b <- fixed_idx[m + 1L]
      if (b - a > 1L) {
        out[(a + 1L):(b - 1L)] <- seq(
          fix_t[a],
          fix_t[b],
          length.out = b - a + 1L
        )[-c(1L, b - a + 1L)]
      }
    }
  }
  last <- fixed_idx[length(fixed_idx)]
  if (last < k) {
    out[(last + 1L):k] <- fix_t[last] + seq_len(k - last) * 0.5
  }
  out
}

# Signed initial loadings and item spreads from sample correlations.
# @param Y Group data.
# @param model Group model.
# @param spread Item standard deviations.
signed_loadings <- function(Y, model, spread) {
  rows <- unique(round(seq(1, nrow(Y), length.out = min(nrow(Y), 2000))))
  L <- model$lambda
  variance <- diag(model$psi)
  sd <- ifelse(is.na(variance), 0.25, sqrt(variance))
  L[is.na(L)] <- 0.25
  for (h in seq_len(model$q)) {
    S <- which(is.na(model$lambda[, h]) | model$lambda[, h] != 0)
    if (length(S) < 2) {
      next
    }
    R <- suppressWarnings(stats::cor(
      Y[rows, S, drop = FALSE],
      use = "pairwise.complete.obs"
    ))
    R[is.na(R)] <- 0
    e <- eigen(R, symmetric = TRUE)
    v <- pmin(pmax(e$vectors[, 1] * sqrt(max(e$values[1] - 1, 0.1)), -0.9), 0.9)
    v <- if (v[1] < 0) -v else v
    fix <- which(!is.na(model$lambda[S, h]) & model$lambda[S, h] != 0)[1]
    if (is.na(variance[h]) && !is.na(fix)) {
      marker_v <- if (abs(v[fix]) < 1e-3) 0.25 else v[fix]
      sd[h] <- abs(marker_v * spread[S[fix]] / model$lambda[S[fix], h])
      v <- v * sign(marker_v * model$lambda[S[fix], h]) * spread[S] / sd[h]
    } else {
      if (is.na(variance[h])) {
        sd[h] <- 1
      }
      if (!is.na(fix)) {
        marker_sign <- sign(v[fix] * model$lambda[S[fix], h])
        if (marker_sign != 0) v <- v * marker_sign
      }
      v <- v * spread[S] / sd[h]
    }
    free <- is.na(model$lambda[S, h])
    L[S[free], h] <- v[free]
  }
  list(loadings = L, sd = sd)
}

# Largest latent-response variance implied by the factors across items.
# @param model `lavaanpl_groups` model.
# @param parameter_vector Engine parameter vector.
# @param nthr Number of thresholds.
implied_variance <- function(model, parameter_vector, nthr) {
  max(
    0,
    unlist(Map(
      function(m, par) {
        if (m$parameterization != "delta" || m$q == 0L) {
          return(0)
        }
        L <- par$lambda %*% inv_ib(par)
        (rowSums((L %*% par$psi) * L) * par$delta^2)[setdiff(
          which(!m$numeric),
          m$implied
        )]
      },
      model$models,
      vector_to_matrices(model, parameter_vector, nthr)
    ))
  )
}

# Shrink loadings and sds until the implied variances fall below 0.95.
# @param fit Internal fit.
# @param init Default starting vector.
shrink_initial_variance <- function(fit, init) {
  lc <- fit$lincon
  type <- engine_constraint_types(fit$model, fit$data$nthr)
  x <- free_coordinates(lc, init)
  free_type <- type[lc$free_idx]
  inhomog_lambda <- any(lc$c[type == "lambda"] != 0)
  shrink_lambda <- free_type == "lambda" &
    (!inhomog_lambda | !lc$constrained_cols[lc$free_idx])
  shrink_delta <- free_type == "logdelta" &
    !lc$constrained_cols[lc$free_idx]
  for (i in seq_len(30L)) {
    full_vec <- expand_free_vector(lc, x)
    if (implied_variance(fit$model, full_vec, fit$data$nthr) < 0.95) {
      return(full_vec)
    }
    x[shrink_lambda] <- 0.8 * x[shrink_lambda]
    x[free_type == "logsd"] <- x[free_type == "logsd"] + log(0.8)
    x[shrink_delta] <- x[shrink_delta] + log(0.8)
  }
  expand_free_vector(lc, x)
}

# Start a direct-covariance fit from the same model fitted with LKJ.
# @param fit Internal fit.
# @param init Starting vector.
warm_start_direct_with_lkj <- function(fit, init) {
  data <- fit$data
  model <- fit$model
  lc <- fit$lincon
  block <- fit$blocks

  # constraints without the covariance rows
  drop_corr <- function(con, blk) {
    if (is.null(con)) {
      return(NULL)
    }
    keep <- rowSums(con$A[, blk == "corr", drop = FALSE] != 0) == 0
    if (any(keep)) list(A = con$A[keep, , drop = FALSE], b = con$b[keep])
  }

  # fit the LKJ version of the model.
  warm_models <- lapply(model$models, function(m) {
    if (m$latcov == "direct") {
      m$latcov <- "lkj"
      m$psi[upper.tri(m$psi) | lower.tri(m$psi)] <- NA
    }
    m
  })
  warm_model <- lavaanpl_groups(
    warm_models,
    drop_corr(model$constraints, block)
  )
  warm <- fit_lavaanpl(
    data,
    warm_model,
    fit$control,
    matrices_to_vector(warm_model, vector_to_matrices(model, init, data$nthr)),
    fit$cores,
    dx_tol = fit$dx_tol
  )
  vector <- matrices_to_vector(
    model,
    vector_to_matrices(warm$model, warm$parameter_vector, data$nthr)
  )
  # back to the constrained space, shrinking covariances until Psi is PD.
  x <- free_coordinates(lc, vector)
  cov_free <- block[lc$free_idx] == "corr"
  for (i in seq_len(20L)) {
    vector <- expand_free_vector(lc, x)
    if (all(is.finite(vector)) && is_psi_pd(model, vector, data$nthr)) {
      break
    }
    x[cov_free] <- 0.8 * x[cov_free]
  }
  # keep the warm start only if it beats init.
  nll <- function(v) -eval_pl(v, fit)$pl / data$n
  start <- expand_free_vector(lc, init[lc$free_idx])
  if (all(is.finite(vector)) && isTRUE(nll(vector) < nll(start))) {
    return(vector)
  }
  init
}
