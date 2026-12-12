source("fixtures/simulate.R")
if (!at_home()) {
  exit_file("Not run on CRAN")
}

#### Data and models ####
p <- 12
n <- 800
loadings_structure <- build_constr_mat(p, 2, "simple")
latent_correlations <- matrix(.3, 2, 2)
diag(latent_correlations) <- 1
items <- sim_data(
  n,
  gen_loadings(loadings_structure, SEED = 1, LB = .4, UB = .8),
  c(-1, 0, 1),
  latent_correlations,
  SEED = 2
)
frame <- as.data.frame(lapply(as.data.frame(items), ordered))
names(frame) <- paste0("y", seq_len(p))
syntax <- "f1 =~ y1 + y2 + y3 + y4 + y5 + y6\nf2 =~ y7 + y8 + y9 + y10 + y11 + y12"
fit_lavaan <- lavaan.pl::pmlcfa(
  syntax,
  frame,
  std.lv = TRUE,
  control = lavaanpl_control("SA")
)
fit_saqn <- lavaan.pl::pmlcfa(
  syntax,
  frame,
  std.lv = TRUE,
  control = lavaanpl_control("SA-QN")
)
fit_qn <- lavaan.pl::pmlcfa(
  syntax,
  frame,
  std.lv = TRUE,
  control = lavaanpl_control("QN")
)

#### lavaanpl_diagnostics() reports the phases and checks of each method ####
local({
  for (x in list(fit_lavaan, fit_saqn, fit_qn)) {
    internal <- x@external$lavaanpl_internal
    d <- lavaanpl_diagnostics(x)
    expect_inherits(d, "lavaanpl_diagnostics")
    expect_identical(d$method, internal$method)
    expect_identical(d$converged, lavaan::lavInspect(x, "converged"))
    expect_equal(nrow(d$parameters), internal$dims$npar)
    expect_true(d$checks$ok[
      d$checks$check == "Observed information positive definite"
    ])
    expect_stdout(print(d), "converged")
  }
  sa <- lavaanpl_diagnostics(fit_lavaan)
  expect_equal(sa$phases$phase, c("Burn-in", "Averaged"))
  expect_equal(sa$parameters$ratio, sa$parameters$noise / sa$parameters$se)
  expect_equal(
    max(sa$parameters$distance),
    fit_lavaan@external$lavaanpl_internal$sto_fit$check$distance
  )
  expect_true("Skipped steps in the averaged phase" %in% sa$checks$check)

  unchecked <- lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("SA")
  )
  expect_false(unchecked@external$lavaanpl_internal$sto_fit$check$done)
  expect_null(unchecked@external$lavaanpl_internal$vars)
  expect_stdout(print(unchecked@external$lavaanpl_internal), "not computed")
  expect_equal(
    max(suppressWarnings(lavaanpl_diagnostics(unchecked))$parameters$distance),
    fit_lavaan@external$lavaanpl_internal$sto_fit$check$distance
  )
  expect_equal(
    suppressWarnings(lavaanpl_diagnostics(unchecked))$checks,
    sa$checks
  )
  expect_false(is.null(
    unchecked@external$lavaanpl_internal$cache$sto_fit
  ))
  rough <- lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("SA", burn_epochs = 2, average_epochs = 2)
  )
  expect_warning(logLik(rough), "SEs from")
  expect_silent(lavaanpl_diagnostics(rough))
  expect_silent(logLik(rough))
  qn_none <- lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    se = "none",
    test = "none"
  )
  expect_null(qn_none@external$lavaanpl_internal$cache$vars)
  logLik(qn_none)
  expect_false(is.null(qn_none@external$lavaanpl_internal$cache$vars))

  saqn <- lavaanpl_diagnostics(fit_saqn)
  expect_equal(saqn$phases$phase, c("Burn-in", "Fisher", "QN"))
  expect_null(saqn$parameters$noise)

  qn <- lavaanpl_diagnostics(fit_qn)
  expect_equal(qn$phases$phase, "QN")
  expect_equal(
    qn$phases$epochs,
    fit_qn@external$lavaanpl_internal$num_fit$info[["neval"]]
  )
  expect_true(all(qn$checks$ok %in% c(TRUE, NA)))
  expect_true(max(qn$parameters$distance) < 1e-3)
  cf_qn <- lavaan::coef(fit_qn)
  expect_equal(
    qn$parameters$estimate,
    unname(cf_qn[qn$parameters$name]),
    tolerance = 1e-12
  )
  expect_equal(
    qn$parameters$se,
    unname(sqrt(diag(lavaan::vcov(fit_qn)))[qn$parameters$name]),
    tolerance = 1e-12
  )
  expect_error(lavaanpl_diagnostics(1), "must come from")
})

#### A saddle point and an exhausted quasi-Newton are flagged ####
local({
  start <- lavaan::coef(fit_lavaan)
  start[grepl("=~", names(start))] <- 0
  saddle <- suppressWarnings(lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    control = lavaanpl_control("SA"),
    start = start
  ))
  d <- lavaanpl_diagnostics(saddle)
  expect_false(d$converged)
  expect_true(all(is.na(d$parameters$ratio)))
  expect_false(d$checks$ok[
    d$checks$check == "Observed information positive definite"
  ])
  expect_stdout(print(d), "NOT converged")
  saddle_lazy <- lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("SA"),
    start = start
  )
  expect_warning(lavaanpl_diagnostics(saddle_lazy), "not positive definite")
  expect_silent(d <- lavaanpl_diagnostics(saddle_lazy))
  expect_false(d$converged)
  expect_false(d$checks$ok[
    d$checks$check == "Observed information positive definite"
  ])

  short <- suppressWarnings(lavaan.pl::pmlcfa(
    syntax,
    frame,
    std.lv = TRUE,
    se = "none",
    test = "none",
    control = lavaanpl_control("QN", maxeval = 5)
  ))
  d <- lavaanpl_diagnostics(short)
  expect_false(d$converged)
  expect_false(d$checks$ok[d$checks$check == "QN evaluations"])
  expect_stdout(print(d), "! QN evaluations")

  neval <- fit_qn@external$lavaanpl_internal$num_fit$info[["neval"]]
  expect_silent(
    near <- lavaan.pl::pmlcfa(
      syntax,
      frame,
      std.lv = TRUE,
      se = "none",
      test = "none",
      control = lavaanpl_control("QN", maxeval = neval - 2)
    )
  )
  expect_identical(near@external$lavaanpl_internal$num_fit$convergence, 3L)
  expect_true(lavaan::lavInspect(near, "converged"))
  expect_true(all(lavaanpl_diagnostics(near)$checks$ok %in% c(TRUE, NA)))
})

#### plot() returns the data of each view, with every phase ####
local({
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  internal <- fit_lavaan@external$lavaanpl_internal
  trace <- plot(fit_lavaan)
  expect_equal(
    nrow(trace),
    length(internal$parameter_vector) * length(internal$sto_fit$path$iter)
  )
  expect_equal(
    unique(trace$epoch),
    internal$sto_fit$path$iter / internal$sto_fit$epoch_length
  )
  expect_equal(levels(droplevels(trace$phase)), c("Burn-in", "Averaged"))
  expect_equal(
    unique(plot(fit_lavaan, "trace", blocks = "lambda")$block),
    "lambda"
  )
  objective <- plot(fit_lavaan, "objective")
  expect_true(all(is.finite(objective$objective)))
  expect_equal(nrow(objective), length(internal$sto_fit$path$iter))
  expect_true("Averaged" %in% objective$phase)
  expect_equal(
    tail(objective$objective, 1),
    -lavaan.pl:::cpp_pl(
      internal$parameter_vector,
      internal$model$models,
      internal$cpp_inputs
    )$pl /
      internal$data$n
  )
  expect_equal(nrow(plot(fit_lavaan, "noise")), internal$dims$npar)

  saqn <- fit_saqn@external$lavaanpl_internal
  path <- saqn$num_fit$path
  expect_equal(tail(path$parameter_vector, 1)[[1]], saqn$parameter_vector)
  expect_true(all(diff(path$nll) < 0))
  trace <- plot(fit_saqn)
  expect_equal(levels(droplevels(trace$phase)), c("Burn-in", "QN"))
  expect_true(all(diff(unique(trace$epoch)) > 0))
  expect_true(all(is.finite(plot(fit_saqn, "objective")$objective)))
  expect_error(
    plot(fit_saqn, "noise"),
    "not fitted by stochastic approximation"
  )

  qn <- fit_qn@external$lavaanpl_internal
  expect_equal(qn$num_fit$path$parameter_vector[[1]], qn$init)
  expect_equal(
    tail(qn$num_fit$path$parameter_vector, 1)[[1]],
    qn$parameter_vector
  )
  trace <- plot(fit_qn)
  expect_equal(levels(droplevels(trace$phase)), "QN")
  expect_equal(min(trace$epoch), 0)
  expect_error(plot(fit_qn, "noise"), "not fitted by stochastic approximation")
  expect_error(plot(fit_qn, "other"))
})
