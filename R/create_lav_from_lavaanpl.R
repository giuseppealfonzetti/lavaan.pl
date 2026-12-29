# Build the fitted lavaan.pl object from the engine fit.
# @param fit `lavaanpl_internal` fit.
# @param vars Output of `compute_var()`, or NULL.
# @param template Unfitted lavaan template (do.fit = FALSE).
# @param se_type Standard error type.
create_lav_from_lavaanpl <- function(
  fit,
  vars = NULL,
  template,
  se_type = template@Options$se
) {
  # engine estimates to lavaan's free parameter vector
  map <- fit$lavaan_map
  x <- as.vector(engine_rows_to_lavaan(
    as.matrix(transform_parameters(
      fit$model,
      fit$parameter_vector,
      fit$data$nthr
    )),
    map$idx,
    map$n_free
  ))

  # sandwich, standard or first-order vcov on lavaan's scale
  vcov_mat <- NULL
  if (!is.null(vars) && !identical(se_type, "none")) {
    delta <- engine_rows_to_lavaan(vars$tr_jacob, map$idx, map$n_free)
    inv_h <- vars$inv_h
    vcov_mat <- switch(
      se_type,
      standard = delta %*% inv_h %*% t(delta) / fit$data$n,
      first.order = {
        inv_j <- tryCatch(
          solve(vars$J),
          error = function(e) {
            cli_abort(
              "First-order information matrix J is singular.",
              class = "lavaanpl_not_pd",
              call = NULL
            )
          }
        )
        delta %*% inv_j %*% t(delta) / fit$data$n
      },
      delta %*% inv_h %*% vars$J %*% inv_h %*% t(delta) / fit$data$n
    )
    attr(vcov_mat, "E.inv") <- delta %*% inv_h %*% t(delta)
    if (!is.null(vars$noise)) {
      vcov_mat <- vcov_mat + delta %*% vars$noise %*% t(delta)
    }
  }
  fit$vars <- vars %||% fit$vars

  # lavaan-style test list from a PLRT result
  format_test <- function(x) {
    sg <- pmax(x$stat.group, 0)
    std <- sum(sg)
    out_test <- list(
      standard = list(
        test = "standard",
        stat = std,
        stat.group = sg,
        df = x$df,
        refdistr = "unknown",
        pvalue = NA
      )
    )
    if ("mean.var.adjusted" %in% tests) {
      out_test$mean.var.adjusted <- list(
        test = "mean.var.adjusted",
        stat = if (x$df == 0) std else x$stat.scaled,
        stat.group = if (x$df == 0) sg else sg / x$scaling.factor,
        df = x$df.scaled,
        pvalue = x$pvalue.scaled,
        scaling.factor = x$scaling.factor,
        scaled.test.stat = std,
        scaled.test = "standard",
        label = "mean+var adjusted correction (PML)",
        shift.parameter = NA,
        trace.UGamma = NA,
        trace.UGamma4 = NA,
        trace.UGamma2 = NA,
        UGamma.eigenvalues = NA
      )
    }
    attr(out_test, "info") <- list(
      ngroups = out@Data@ngroups,
      group.label = out@Data@group.label,
      information = out@Options$information,
      h1.information = out@Options$h1.information,
      observed.information = out@Options$observed.information
    )
    out_test
  }

  # estimates and implied moments
  out <- new("lavaan.pl", template)
  out@Model <- lavaan::lav_model_set_parameters(out@Model, x)
  out@implied <- lavaan::lav_model_implied(out@Model)
  out@ParTable$est <- lavaan::lav_model_get_parameters(
    out@Model,
    type = "user",
    extra = TRUE
  )
  out@Fit@x <- x
  out@Fit@est <- out@ParTable$est
  out@Options$do.fit <- TRUE

  # log-likelihood and convergence
  group_logl <- eval_group_logl(fit)
  logl <- sum(group_logl)
  group_n <- vapply(fit$cpp_inputs, function(d) d$N, numeric(1))
  out@optim[c("x", "npar", "logl", "fx")] <- list(
    x,
    length(x),
    logl,
    -logl / fit$data$n
  )
  out@optim$logl.group <- group_logl
  out@optim$fx.group <- -group_logl / group_n
  if (fit$method != "SA") {
    out@optim$iterations <- as.integer(fit$num_fit$info[["neval"]])
    out@optim$converged <- isTRUE(fit$num_fit$converged)
  } else {
    out@optim$iterations <- as.integer(fit$sto_fit$iterations)
    out@optim$converged <- fit$sto_fit$converged
  }

  # standard errors and tests
  needs_test <- !identical(out@Options$test, "none") &&
    !identical(fit$sto_fit$check$pd, FALSE)
  if (needs_test && is.null(fit$vars)) {
    fit$vars <- compute_var(fit)
  }

  if (is.null(vcov_mat) && se_type %in% c("none", "bootstrap")) {
    out@Options$se <- se_type
  } else {
    out <- populate_lavaan_se(
      out,
      vcov_mat = vcov_mat %||% matrix(as.numeric(NA), length(x), length(x)),
      se_type = se_type,
      information = out@Options$information[1L]
    )
  }

  if (needs_test) {
    fit$plrt <- fit$plrt %||% compute_plrt(fit, fit$vars)
    tests <- setdiff(out@Options$test, "standard")
    for (t in setdiff(tests, "mean.var.adjusted")) {
      cli_warn(
        "test option {.val {t}} not available for estimator PML.",
        class = "lavaanpl_unsupported"
      )
    }
    out@test <- format_test(fit$plrt$model)
    out@baseline <- list(test = format_test(fit$plrt$baseline))
    out@h1$logl <- list(
      loglik = fit$plrt$saturated$logl,
      loglik.group = fit$plrt$saturated$logl.group
    )
  }

  # mirror optim results into @loglik and @Fit
  out@loglik$loglik <- logl
  out@loglik$loglik.group <- group_logl

  for (s in c(
    "npar",
    "fx",
    "fx.group",
    "logl",
    "logl.group",
    "iterations",
    "converged"
  )) {
    slot(out@Fit, s) <- out@optim[[s]]
  }
  out@Fit@test <- out@test
  cx <- out@Model@conditional.x
  out@Fit@Sigma.hat <- if (cx) out@implied$res.cov else out@implied$cov
  out@Fit@Mu.hat <- if (cx) out@implied$res.int else out@implied$mean
  out@Fit@TH <- if (cx) out@implied$res.th else out@implied$th

  # timing, engine fit and gradient
  out@timing$optim <- c(elapsed = fit$rtime)
  out@timing$vcov <- c(elapsed = fit$vars$rtime %||% 0)
  out@timing$total <- out@timing$total + fit$rtime + out@timing$vcov
  out@external <- list(lavaanpl_internal = fit)

  g <- engine_inspect_matrix(out, "gradient", FALSE, FALSE)
  if (!is.null(g)) {
    out@optim$dx <- as.vector(g) / fit$data$n
  }
  if (isTRUE(out@Options$check.post)) {
    lavaan::lavInspect(out, "post.check")
  }
  out
}

# Write a vcov matrix and standard errors into a lavaan.pl object.
# @param out `lavaan.pl` object.
# @param vcov_mat Vcov of lavaan's free parameters.
# @param se_type Standard error type.
# @param information Information type recorded in `@vcov`.
populate_lavaan_se <- function(out, vcov_mat, se_type, information) {
  out@Options$se <- se_type
  out@vcov <- list(
    se = se_type,
    information = information,
    vcov = vcov_mat
  )
  out@ParTable$se <- lavaan::lav_model_vcov_se(
    out@Model,
    out@ParTable,
    vcov = vcov_mat
  )
  out@Fit@se <- out@ParTable$se
  if ("names" %in% names(out@pta)) {
    out@pta$names <- names(out@ParTable)
  }
  out
}

# Build an unfitted lavaan.pl S4 object when do.fit = FALSE.
# @param spec Output of `spec_from_lavaan()`.
# @param template Unfitted lavaan template.
# @param control Control object from `lavaanpl_control()`.
# @param ncores Number of threads.
# @param mc Matched call.
# @param warnings Warnings raised while building the fit.
create_unfitted_lavaanpl <- function(
  spec,
  template,
  control,
  ncores,
  mc,
  warnings = character()
) {
  fit <- fit_lavaanpl(
    spec$data,
    spec$model,
    control,
    ncores = ncores,
    lavaan_map = spec$lavaan_map,
    do_fit = FALSE
  )
  fit$warnings <- warnings
  out <- new("lavaan.pl", template)
  out@call <- mc
  out@Options$do.fit <- FALSE
  out@external <- list(lavaanpl_internal = fit)
  out
}
