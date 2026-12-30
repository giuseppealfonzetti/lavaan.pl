source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

has_tinyplot <- requireNamespace("tinyplot", quietly = TRUE)

#### lavaanpl_diagnostics() and plot() on LSAT for QN, subsampled SA, and SA-QN ####
local({
  if (has_tinyplot) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  run_plot <- function(expr) {
    if (has_tinyplot) {
      expr
    } else {
      val <- NULL
      expect_warning(
        val <- expr,
        "tinyplot",
        class = "lavaanpl_plot",
        strict = TRUE
      )
      val
    }
  }

  fit_qn <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
  fit_sa <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  fit_saqn <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    control = lavaanpl_control("SA-QN", pairs_per_iteration = 4)
  )

  for (fit in list(fit_qn, fit_sa, fit_saqn)) {
    int <- get_lavaanpl_internal(fit)
    d <- lavaanpl_diagnostics(fit)
    expect_inherits(d, "lavaanpl_diagnostics", info = int$method)
    expect_identical(d$method, int$method, info = int$method)
    expect_identical(
      d$converged,
      lavInspect(fit, "converged"),
      info = int$method
    )
    expect_equal(nrow(d$parameters), int$dims$npar, info = int$method)
    expect_true(
      d$checks$ok[d$checks$check == "Observed information positive definite"],
      info = int$method
    )
    expect_stdout(print(d), "converged", info = int$method)
  }

  int_sa <- get_lavaanpl_internal(fit_sa)
  d_sa <- lavaanpl_diagnostics(fit_sa)
  expect_equal(
    d_sa$phases$phase,
    c("Burn-in (warm-up)", "Burn-in (SQN)", "Averaging")
  )
  expect_equal(
    sum(d_sa$phases$passes),
    int_sa$sto_fit$total_passes,
    tolerance = 1e-12
  )
  expect_equal(max(d_sa$parameters$distance), int_sa$sto_fit$check$distance)
  expect_true(all(d_sa$parameters$noise > 0))
  expect_equal(
    d_sa$parameters$ratio,
    d_sa$parameters$noise / d_sa$parameters$se
  )
  for (chk in c(
    "Skipped steps in averaging",
    "Batch-means noise / naive SE",
    "SQN curvature pairs",
    "Backtracking halvings"
  )) {
    expect_true(chk %in% d_sa$checks$check, info = chk)
  }

  qn_int <- get_lavaanpl_internal(fit_qn)
  d_qn <- lavaanpl_diagnostics(fit_qn)
  expect_equal(d_qn$phases$phase, "QN")
  expect_equal(d_qn$phases$iterations, qn_int$num_fit$info[["neval"]])
  expect_true(all(d_qn$checks$ok %in% c(TRUE, NA)))
  expect_true(max(d_qn$parameters$distance) < 1e-3)
  cf_qn <- coef(fit_qn)
  expect_equal(
    d_qn$parameters$estimate,
    unname(cf_qn[d_qn$parameters$name]),
    tolerance = 1e-12
  )
  expect_equal(
    d_qn$parameters$se,
    unname(sqrt(diag(vcov(fit_qn)))[d_qn$parameters$name]),
    tolerance = 1e-12
  )
  expect_equal(qn_int$num_fit$path$parameter_vector[[1]], qn_int$init)
  expect_equal(
    tail(qn_int$num_fit$path$parameter_vector, 1)[[1]],
    qn_int$parameter_vector
  )

  saqn_int <- get_lavaanpl_internal(fit_saqn)
  d_saqn <- lavaanpl_diagnostics(fit_saqn)
  expect_equal(
    d_saqn$phases$phase,
    c("Burn-in (warm-up)", "Burn-in (SQN)", "Fisher", "QN")
  )
  expect_null(d_saqn$parameters$noise)
  expect_equal(
    tail(saqn_int$num_fit$path$parameter_vector, 1)[[1]],
    saqn_int$parameter_vector
  )
  expect_true(all(diff(saqn_int$num_fit$path$nll) < 0))

  unchecked <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  int_un <- get_lavaanpl_internal(unchecked)
  expect_false(int_un$sto_fit$check$done)
  expect_null(int_un$vars)
  out_un <- capture.output(print(int_un))
  expect_true(any(grepl("not computed\\s*$", out_un)))
  expect_false(any(grepl("not computed standard errors", out_un)))
  d_un <- suppressWarnings(lavaanpl_diagnostics(unchecked))
  expect_equal(max(d_un$parameters$distance), int_sa$sto_fit$check$distance)
  expect_equal(d_un$checks, d_sa$checks)
  expect_false(is.null(get_lavaanpl_internal(unchecked, "cache")$sto_fit))

  start_rough <- coef(fit_qn)
  start_rough[grepl("\\|", names(start_rough))] <-
    start_rough[grepl("\\|", names(start_rough))] + 0.3
  rough <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    test = "none",
    start = start_rough,
    control = lavaanpl_control(
      "SA",
      pairs_per_iteration = 4,
      burn_iterations = 2,
      average_iterations = 2
    )
  )
  expect_warning(
    logLik(rough),
    "SEs from",
    class = "lavaanpl_convergence",
    strict = TRUE
  )
  expect_silent(d_rough <- lavaanpl_diagnostics(rough))
  expect_equal(d_rough$phases$phase, c("Burn-in (warm-up)", "Averaging"))
  expect_true(grepl(
    "< 2 batches",
    d_rough$checks$value[
      d_rough$checks$check == "Batch-means noise / naive SE"
    ]
  ))
  expect_silent(logLik(rough))

  qn_none <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "none", test = "none")
  expect_null(get_lavaanpl_internal(qn_none, "cache")$vars)
  logLik(qn_none)
  expect_false(is.null(get_lavaanpl_internal(qn_none, "cache")$vars))

  fit_saqn_nf <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    control = lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      full_fisher = FALSE,
      nstarts = 2
    )
  )
  saqn_nf <- lavaanpl_diagnostics(fit_saqn_nf)
  expect_equal(
    saqn_nf$phases$phase,
    c("Burn-in (warm-up)", "Burn-in (SQN)", "QN")
  )
  expect_true(
    "Pairwise log-likelihood spread across starts" %in% saqn_nf$checks$check
  )

  short <- suppressWarnings(pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("QN", maxeval = 2)
  ))
  d_short <- lavaanpl_diagnostics(short)
  expect_false(d_short$converged)
  expect_false(d_short$checks$ok[d_short$checks$check == "QN evaluations"])
  expect_stdout(print(d_short), "! QN evaluations")

  expect_error(
    lavaanpl_diagnostics(1),
    "must come from",
    class = "lavaanpl_args"
  )
  expect_error(
    plot(fit_sa, "trace", blocks = "nonexistent"),
    "No parameters match",
    class = "lavaanpl_args"
  )
  expect_error(
    plot(fit_saqn, "noise"),
    "only available for",
    class = "lavaanpl_args"
  )
  expect_error(
    plot(fit_qn, "noise"),
    "only available for",
    class = "lavaanpl_args"
  )
  expect_error(plot(fit_qn, "other"))

  trace <- run_plot(plot(fit_sa))
  expect_equal(
    nrow(trace),
    int_sa$dims$npar * length(int_sa$sto_fit$path$iter)
  )
  expect_equal(
    unique(trace$passes),
    int_sa$sto_fit$path$iter *
      int_sa$sto_fit$pairs_per_iteration /
      int_sa$data$pairs
  )
  expect_equal(
    levels(droplevels(trace$phase)),
    c("Burn-in (warm-up)", "Burn-in (SQN)", "Averaging")
  )
  expect_equal(
    unique(run_plot(plot(fit_sa, "trace", blocks = "lambda"))$block),
    "lambda"
  )

  obj <- run_plot(plot(fit_sa, "objective"))
  expect_true(all(is.finite(obj$objective)))
  expect_equal(nrow(obj), length(int_sa$sto_fit$path$iter))
  expect_true("Averaging" %in% obj$phase)
  expect_equal(
    tail(obj$objective, 1),
    as.numeric(fitMeasures(fit_sa, "fmin")),
    tolerance = 1e-12
  )

  noise_df <- run_plot(plot(fit_sa, "noise"))
  expect_equal(nrow(noise_df), int_sa$dims$npar)
  expect_true(all(noise_df$ratio > 0))
  expect_equal(
    unique(run_plot(plot(fit_sa, "noise", blocks = "lambda"))$block),
    "lambda"
  )

  trace_saqn <- run_plot(plot(fit_saqn))
  expect_equal(
    levels(droplevels(trace_saqn$phase)),
    c("Burn-in (warm-up)", "Burn-in (SQN)", "QN")
  )
  expect_true(all(diff(unique(trace_saqn$passes)) > 0))
  expect_true(all(is.finite(run_plot(plot(fit_saqn, "objective"))$objective)))

  trace_qn <- run_plot(plot(fit_qn))
  expect_equal(levels(droplevels(trace_qn$phase)), "QN")
  expect_equal(min(trace_qn$passes), 0)

  if (has_tinyplot) {
    expect_warning(
      plot(fit_sa, "objective", blocks = "lambda"),
      "ignored",
      class = "lavaanpl_plot",
      strict = TRUE
    )
    fit_fullpair <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      test = "none",
      control = lavaanpl_control("SA")
    )
    expect_message(
      fp_noise <- plot(fit_fullpair, "noise"),
      "full-pair SA"
    )
    expect_true(all(fp_noise$ratio == 0))
  }
})

#### Saddle point and near-optimum QN diagnostics on a two-factor model ####
if (at_home()) {
  local({
    if (has_tinyplot) {
      grDevices::pdf(NULL)
      on.exit(grDevices::dev.off(), add = TRUE)
    }
    p <- 12
    n <- 800
    loadings_structure <- build_loadings(p, 2, "simple")
    latent_correlations <- matrix(.3, 2, 2)
    diag(latent_correlations) <- 1
    items <- sim_ordinal_data(
      n,
      gen_loadings(loadings_structure, seed = 1, lb = .4, ub = .8),
      c(-1, 0, 1),
      latent_correlations,
      seed = 2
    )
    frame <- as.data.frame(lapply(as.data.frame(items), ordered))
    names(frame) <- paste0("y", seq_len(p))
    syntax <- "f1 =~ y1 + y2 + y3 + y4 + y5 + y6\nf2 =~ y7 + y8 + y9 + y10 + y11 + y12"

    fit_qn <- pmlcfa(
      syntax,
      frame,
      std.lv = TRUE,
      se = "none",
      test = "none",
      control = lavaanpl_control("QN")
    )
    neval <- get_lavaanpl_internal(fit_qn, "num_fit")$info[["neval"]]
    expect_silent(
      near <- pmlcfa(
        syntax,
        frame,
        std.lv = TRUE,
        se = "none",
        test = "none",
        control = lavaanpl_control("QN", maxeval = neval - 2)
      )
    )
    expect_identical(get_lavaanpl_internal(near, "num_fit")$convergence, 3L)
    expect_true(lavInspect(near, "converged"))
    expect_true(all(lavaanpl_diagnostics(near)$checks$ok %in% c(TRUE, NA)))

    start <- coef(fit_qn)
    start[grepl("=~", names(start))] <- 0
    expect_warning(
      saddle <- pmlcfa(
        syntax,
        frame,
        std.lv = TRUE,
        test = "mean.var.adjusted",
        control = lavaanpl_control("SA"),
        start = start
      ),
      "not positive definite",
      class = "lavaanpl_convergence"
    )
    d_sad <- lavaanpl_diagnostics(saddle)
    expect_false(d_sad$converged)
    expect_false(lavInspect(saddle, "converged"))
    expect_true(all(is.na(d_sad$parameters$ratio)))
    expect_false(d_sad$checks$ok[
      d_sad$checks$check == "Observed information positive definite"
    ])
    expect_true(is.na(d_sad$checks$ok[
      d_sad$checks$check == "Largest coordinate one-Newton-step/standard error"
    ]))
    expect_stdout(print(d_sad), "NOT converged")
    expect_true(is.matrix(lavInspect(saddle, "vcov")))
    expect_true(all(is.na(lavInspect(saddle, "vcov"))))
    expect_true(all(
      is.na(parameterEstimates(saddle)$se) |
        parameterEstimates(saddle)$se == 0
    ))
    expect_true(is.matrix(lavInspect(saddle, "information.observed")))
    expect_error(
      lavTestLRT(saddle, fit_qn),
      "not positive definite",
      class = "lavaanpl_not_pd"
    )
    if (has_tinyplot) {
      expect_warning(
        plot(saddle, "noise"),
        "Optimisation noise is not available",
        class = "lavaanpl_plot",
        strict = TRUE
      )
    }

    saddle_lazy <- pmlcfa(
      syntax,
      frame,
      std.lv = TRUE,
      se = "none",
      test = "none",
      control = lavaanpl_control("SA"),
      start = start
    )
    expect_warning(
      lavaanpl_diagnostics(saddle_lazy),
      "not positive definite",
      class = "lavaanpl_convergence",
      strict = TRUE
    )
    expect_silent(d_sl <- lavaanpl_diagnostics(saddle_lazy))
    expect_false(d_sl$converged)
    expect_false(lavInspect(saddle_lazy, "converged"))
    expect_error(
      logLik(saddle_lazy),
      "not positive definite",
      class = "lavaanpl_not_pd"
    )
  })
}
