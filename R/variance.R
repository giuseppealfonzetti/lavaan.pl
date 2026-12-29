# Variance of the estimates: computes H, inv_h, J, sandwich asymptotic variance,
# SA optimisation noise, and one-Newton-step distance from the optimum.
# @param obj Internal fit.
# @param numderiv Numerical Hessian from the analytic gradient.
compute_var <- function(obj, numderiv = FALSE) {
  if (!numderiv && identical(current_sto_fit(obj)$check$pd, FALSE)) {
    cli_abort(
      "H not positive definite.",
      class = "lavaanpl_not_pd",
      call = NULL
    )
  }
  # memo in fit$vars or fit$cache$vars, keyed on the estimate.
  cached <- obj$vars %||% obj$cache$vars
  if (
    !numderiv &&
      identical(cached$parameter_vector, obj$parameter_vector) &&
      !is.null(obj$parameter_vector)
  ) {
    return(cached)
  }
  start_time <- Sys.time()
  lc <- obj$lincon
  n <- obj$data$n
  # Jacobian of the transformed parameters in the free ones.
  tr_jacob <- project_jacobian(
    lc,
    transform_jacobian(obj$model, obj$parameter_vector, obj$data$nthr)
  )

  # full-space H and J; numerical H symmetrised as in lavaan.
  HJ <- with_rcpp_threads(obj$cores, {
    hj <- eval_sandwich(
      obj$parameter_vector,
      obj,
      sa = obj$method == "SA"
    )
    if (numderiv) {
      H <- numDeriv::jacobian(
        function(v) {
          -eval_pl(v, obj, order = 1L)$gradient / n
        },
        obj$parameter_vector
      )
      hj$H <- 0.5 * (H + t(H))
    }
    hj
  })
  # free-space H and J, inverse H by Cholesky.
  H <- project_symmetric(lc, HJ$H)
  J <- project_symmetric(lc, HJ$J)
  R <- tryCatch(
    chol(H),
    error = function(e) {
      cli_abort(
        "H not positive definite.",
        class = "lavaanpl_not_pd",
        call = NULL
      )
    }
  )
  inv_h <- chol2inv(R)
  sandwich <- inv_h %*% J %*% inv_h
  asymptotic_variance <- rowSums((tr_jacob %*% sandwich) * tr_jacob)
  g <- project_gradient(lc, HJ$gradient)
  # SA noise from the pair-sampling variance of the gradient.
  opt_noise <- NA
  noise <- NULL
  if (obj$method == "SA") {
    P <- obj$data$pairs
    ppi <- obj$sto_fit$pairs_per_iteration
    G <- g / n
    pairvar <- project_symmetric(lc, HJ$pairvar)
    V <- (P - ppi) / (ppi * max(P - 1, 1)) * (P * pairvar / n^2 - tcrossprod(G))
    noise <- inv_h %*% V %*% inv_h / obj$sto_fit$averaged
    opt_noise <- rowSums((tr_jacob %*% noise) * tr_jacob)
  }
  # one Newton step on the transformed scale.
  step <- as.vector(inv_h %*% g) / n
  step <- abs(as.vector(tr_jacob %*% step))
  se <- sqrt(pmax(asymptotic_variance, 0) / n)
  vars <- list(
    tr_jacob = tr_jacob,
    H = H,
    inv_h = inv_h,
    J = J,
    H_full = HJ$H,
    J_full = HJ$J,
    asymptotic_variance = asymptotic_variance,
    se = se,
    optimisation_noise = opt_noise,
    noise = noise,
    step = step,
    distance = ifelse(se > 0, step / se, 0),
    parameter_vector = obj$parameter_vector,
    rtime = as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  )
  # numerical H is never cached.
  if (!numderiv && is.environment(obj$cache)) {
    obj$cache$vars <- vars
  }
  vars
}
