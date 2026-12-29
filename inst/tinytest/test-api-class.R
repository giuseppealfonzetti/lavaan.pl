source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

fit_lsat <- pmlcfa(
  lsat_model,
  LSAT,
  std.lv = TRUE,
  test = "mean.var.adjusted"
)
plain_lsat <- as(fit_lsat, "lavaan")

#### Delegated S4 methods and accessors match lavaan on the same fit ####
local({
  expect_inherits(fit_lsat, "lavaan.pl")
  expect_true(is(fit_lsat, "lavaan"))
  expect_equal(coef(fit_lsat), lavaan::coef(plain_lsat))
  expect_equal(vcov(fit_lsat), lavaan::vcov(plain_lsat))
  expect_equal(nobs(fit_lsat), lavaan::nobs(plain_lsat))
  expect_equal(fitted(fit_lsat), lavaan::fitted(plain_lsat))
  expect_equal(fitted.values(fit_lsat), lavaan::fitted.values(plain_lsat))
  expect_equal(predict(fit_lsat), lavaan::predict(plain_lsat))
  expect_equal(
    fitMeasures(fit_lsat, c("chisq", "df", "cfi")),
    lavaan::fitMeasures(plain_lsat, c("chisq", "df", "cfi"))
  )
  expect_equal(
    lavInspect(fit_lsat, "std.se"),
    lavaan::lavInspect(plain_lsat, "std.se")
  )
  expect_true(all(is.finite(unlist(lavInspect(fit_lsat, "std.se")$lambda))))
  expect_equal(lavTech(fit_lsat, "est"), lavaan::lavTech(plain_lsat, "est"))

  expect_inherits(get_lavaanpl_internal(fit_lsat), "lavaanpl_internal")
  expect_identical(
    get_lavaanpl_internal(fit_lsat, "method"),
    get_lavaanpl_internal(fit_lsat)$method
  )
  expect_error(
    get_lavaanpl_internal(fit_lsat, "nonexistent"),
    "not found",
    class = "lavaanpl_args"
  )
  expect_error(
    get_lavaanpl_internal(fit_lsat, 1L),
    "single character string",
    class = "lavaanpl_args"
  )
  expect_error(
    get_lavaanpl_internal(plain_lsat),
    "must come from",
    class = "lavaanpl_args"
  )
  expect_error(get_lavaanpl_internal(list()), class = "lavaanpl_args")

  shown <- capture.output(fit_lsat)
  expect_true(startsWith(
    shown[1],
    paste("lavaan.pl", get_lavaanpl_internal(fit_lsat, "version"))
  ))
  expect_false(startsWith(shown[1], "lavaan "))
  if (at_home()) {
    expect_identical(
      get_lavaanpl_internal(fit_lsat),
      fit_lsat@external$lavaanpl_internal
    )
    plain_copy <- plain_lsat
    plain_copy@Options$optim.method <- get_lavaanpl_internal(fit_lsat, "method")
    plain_shown <- capture.output(plain_copy)
    expect_equal(shown[-1], plain_shown[-1])
    expect_false(any(startsWith(shown, paste("lavaan", plain_copy@version[1]))))
  }
})

#### Engine results populate lavaan accessors without a second lavaan fit ####
local({
  frame <- bfi_sample(c("A1", "A2", "A3", "C1", "C2", "C3"), 400)
  set.seed(2)
  frame$x1 <- rbinom(400, 1, 0.5)
  frame$w <- runif(400, .5, 2)
  syntax <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nC ~ x1"
  fit <- pmlsem(syntax, frame, std.lv = TRUE, sampling.weights = "w")
  engine_fit <- get_lavaanpl_internal(fit)
  logl <- lavaan.pl:::with_rcpp_threads(
    engine_fit$cores,
    lavaan.pl:::eval_pl(engine_fit$parameter_vector, engine_fit)
  )$pl
  opt <- lavTech(fit, "optim")
  expect_identical(as.numeric(lavInspect(fit, "loglik")), logl)
  expect_identical(as.numeric(logLik(fit)), logl)
  expect_equal(opt$fx, -logl / nobs(fit), tolerance = 1e-10)
  expect_true(lavInspect(fit, "converged"))
  expect_true(max(abs(colSums(lavScores(fit)))) / nobs(fit) < 1e-4)
  expect_equal(length(opt$dx), opt$npar)
  expect_equal(opt$dx, as.numeric(lavInspect(fit, "gradient")) / nobs(fit))
  expect_equal(
    as.numeric(fitMeasures(fit, "fmin")),
    -logl / nobs(fit),
    tolerance = 1e-10
  )
  expect_equal(unname(vcov(fit)[1, 1]), parameterEstimates(fit)$se[1]^2)
  expect_false(isTRUE(all.equal(
    lavInspect(fit, "start")$lambda,
    lavInspect(fit, "est")$lambda,
    check.attributes = FALSE
  )))
  expect_warning(
    suppressMessages(pmlcfa(
      "A =~ A1 + A2\nC =~ C1 + C2 + C3",
      frame,
      std.lv = TRUE,
      se = "none",
      test = "none"
    )),
    "ov variances are negative"
  )
  if (at_home()) {
    expect_identical(fit@Fit@fx, fit@optim$fx)
    expect_identical(fit@Fit@converged, fit@optim$converged)
    expect_identical(fit@loglik$loglik, fit@optim$logl)
    expect_identical(fit@optim$logl, logl)
    refit <- lavaan::lavaan(
      slotOptions = fit@Options,
      slotParTable = fit@ParTable,
      slotSampleStats = fit@SampleStats,
      slotData = fit@Data
    )
    expect_true(lavInspect(refit, "converged"))
  }
})

#### residuals() and resid() handle single-group, covariates, multigroup, and samplestats = FALSE ####
local({
  expect_equal(
    residuals(fit_lsat, type = "cor"),
    lavaan::residuals(plain_lsat, type = "cor")
  )
  expect_equal(
    resid(fit_lsat, type = "cor"),
    lavaan::resid(plain_lsat, type = "cor")
  )
  expect_equal(
    residuals(fit_lsat, type = "raw"),
    lavaan::residuals(plain_lsat, type = "raw")
  )
  expect_equal(
    resid(fit_lsat, type = "raw"),
    lavaan::resid(plain_lsat, type = "raw")
  )

  set.seed(1)
  lsat_x <- cbind(LSAT[1:300, ], x1 = rbinom(300, 1, 0.5))
  fit_x <- pmlsem(
    paste(lsat_model, "\neta ~ x1"),
    lsat_x,
    ordered = paste0("y", 1:5),
    std.lv = TRUE,
    se = "none",
    test = "none"
  )
  res_x <- residuals(fit_x, type = "raw")
  expect_true("res.cov" %in% names(res_x))
  expect_equal(dim(res_x$res.cov), c(5L, 5L))

  lsat_mg <- cbind(LSAT[1:300, ], g = rep(c("a", "b"), length.out = 300))
  fit_mg <- pmlcfa(
    lsat_model,
    lsat_mg,
    group = "g",
    std.lv = TRUE,
    se = "none",
    test = "none"
  )
  res_mg <- residuals(fit_mg, type = "cor")
  expect_identical(names(res_mg), c("a", "b"))

  fit_ns <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    test = "none",
    samplestats = FALSE
  )
  expect_true(all(is.finite(parameterEstimates(fit_ns)$est)))
  expect_error(
    residuals(fit_ns),
    "sample statistics",
    class = "lavaanpl_unsupported"
  )
  expect_error(
    resid(fit_ns),
    "sample statistics",
    class = "lavaanpl_unsupported"
  )
})

#### parameterEstimates(), standardizedSolution(), aliases, and lavaan delegation ####
local({
  expect_equal(
    parameterEstimates(fit_lsat),
    lavaan::parameterEstimates(plain_lsat)
  )
  expect_equal(
    parameterestimates(fit_lsat),
    lavaan::parameterEstimates(plain_lsat)
  )
  expect_equal(
    lavParameterEstimates(fit_lsat),
    lavaan::parameterEstimates(plain_lsat)
  )
  expect_true(all(is.finite(parameterEstimates(fit_lsat)$se)))
  expect_equal(
    standardizedSolution(fit_lsat),
    lavaan::standardizedSolution(plain_lsat)
  )
  expect_equal(
    standardizedsolution(fit_lsat),
    lavaan::standardizedSolution(plain_lsat)
  )
  expect_equal(
    standardisedSolution(fit_lsat),
    lavaan::standardizedSolution(plain_lsat)
  )
  expect_equal(
    standardisedsolution(fit_lsat),
    lavaan::standardizedSolution(plain_lsat)
  )
  expect_null(lavaan::parameterEstimates(fit_lsat)$se)

  lavaan_fit <- lavaan::cfa("eta =~ y1 + y2 + y3", LSAT)
  expect_equal(
    parameterEstimates(lavaan_fit),
    lavaan::parameterEstimates(lavaan_fit)
  )
  expect_equal(
    standardizedSolution(lavaan_fit),
    lavaan::standardizedSolution(lavaan_fit)
  )
})

#### lavaan.pl S4 method tables only register lavaan.pl signatures ####
local({
  ns <- asNamespace("lavaan.pl")
  tables <- ls(ns, pattern = "^\\.__T__", all.names = TRUE)
  expect_true(length(tables) > 0L)
  for (tn in tables) {
    sigs <- ls(get(tn, envir = ns), all.names = TRUE)
    expect_identical(sigs, "lavaan.pl", info = tn)
  }
})
