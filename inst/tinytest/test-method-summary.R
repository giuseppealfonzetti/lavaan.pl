source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

fit_lsat <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)

#### summary() and show() keep lavaan's inference and replace the header ####
local({
  out <- capture.output(summary(fit_lsat, standardized = TRUE))
  expect_true(startsWith(
    out[1],
    paste("lavaan.pl", get_lavaanpl_internal(fit_lsat, "version"))
  ))
  expect_true(any(grepl("Std.Err", out, fixed = TRUE)))
  s <- summary(fit_lsat)
  expect_inherits(s, "lavaan.pl.summary")
  expect_stdout(print(s), "lavaan.pl")

  no_hdr <- capture.output(summary(fit_lsat, header = FALSE))
  expect_false(any(startsWith(no_hdr, "lavaan.pl")))

  if (at_home()) {
    plain <- as(fit_lsat, "lavaan")
    plain@Options$optim.method <- get_lavaanpl_internal(fit_lsat, "method")
    plain_out <- capture.output(lavaan::summary(plain, standardized = TRUE))
    expect_equal(out[-1], plain_out[-1])
  }

  unfitted <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    control = lavaanpl_control("QN"),
    do.fit = FALSE
  )
  expect_true(any(grepl("QN", capture.output(show(unfitted)), fixed = TRUE)))
  expect_identical(summary(unfitted)$header$optim.method, "QN")
})

#### fitMeasures() and summary(fit.measures = TRUE) work with samplestats = FALSE ####
local({
  fit_ns <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, samplestats = FALSE)

  fm_ns <- fitMeasures(fit_ns)
  expect_inherits(fm_ns, "lavaan.vector")
  keys <- c(
    "npar",
    "ntotal",
    "chisq",
    "df",
    "chisq.scaled",
    "df.scaled",
    "pvalue.scaled",
    "chisq.scaling.factor",
    "baseline.chisq",
    "baseline.df",
    "baseline.chisq.scaled",
    "baseline.df.scaled",
    "baseline.pvalue.scaled",
    "baseline.chisq.scaling.factor",
    "cfi",
    "tli",
    "cfi.scaled",
    "tli.scaled",
    "logl",
    "efp",
    "pl_aic",
    "pl_bic"
  )
  expect_equal(
    as.numeric(fitMeasures(fit_ns, keys)),
    as.numeric(fitMeasures(fit_lsat, keys)),
    tolerance = 1e-6
  )

  mg_syntax <- "A =~ A1 + A2 + A3 + A4"
  mg_data <- bfi_sample(paste0("A", 1:4), 400)
  mg_full <- pmlcfa(mg_syntax, mg_data, group = "gender", std.lv = TRUE)
  mg_ns <- pmlcfa(
    mg_syntax,
    mg_data,
    group = "gender",
    std.lv = TRUE,
    samplestats = FALSE
  )
  fm_mg_ns <- fitMeasures(mg_ns)
  fm_mg_full <- fitMeasures(mg_full)
  shared <- intersect(names(fm_mg_ns), names(fm_mg_full))
  expect_true(all(keys[keys != "ntotal"] %in% shared))
  expect_equal(
    unclass(fm_mg_ns)[shared],
    unclass(fm_mg_full)[shared],
    tolerance = 1e-6
  )

  out_ns <- capture.output(summary(fit_ns, fit.measures = TRUE))
  expect_true(any(grepl("Comparative Fit Index", out_ns, fixed = TRUE)))
  expect_true(any(grepl("Model Test Baseline Model", out_ns, fixed = TRUE)))

  fit_ns_notest <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    test = "none"
  )
  expect_inherits(fitMeasures(fit_ns_notest), "lavaan.vector")
  out_notest <- capture.output(summary(fit_ns_notest, fit.measures = TRUE))
  expect_true(length(out_notest) > 0L)

  s_full <- summary(fit_lsat, fit.measures = TRUE)
  expect_equal(
    as.numeric(s_full$fit[c(
      "logl",
      "unrestricted.logl",
      "efp",
      "pl_aic",
      "pl_bic"
    )]),
    as.numeric(fitMeasures(
      fit_lsat,
      c("logl", "unrestricted.logl", "efp", "pl_aic", "pl_bic")
    )),
    tolerance = 1e-8
  )
  out_full <- capture.output(print(s_full))
  expect_true(any(grepl(
    "Pairwise Loglikelihood and Information Criteria:",
    out_full,
    fixed = TRUE
  )))
  expect_true(any(grepl(
    "Loglikelihood unrestricted model (H1)",
    out_full,
    fixed = TRUE
  )))
  expect_true(any(grepl("Pairwise Akaike (PL-AIC)", out_full, fixed = TRUE)))
  expect_true(any(grepl("Pairwise Bayesian (PL-BIC)", out_full, fixed = TRUE)))
  expect_false(any(grepl("Akaike (AIC)", out_full, fixed = TRUE)))

  out_nd4 <- capture.output(summary(fit_lsat, fit.measures = TRUE, nd = 4L))
  aic_line <- out_nd4[grepl("Pairwise Akaike (PL-AIC)", out_nd4, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{4}$", aic_line))

  out_nd5 <- capture.output(print(s_full, nd = 5L))
  aic_line5 <- out_nd5[grepl("Pairwise Akaike (PL-AIC)", out_nd5, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{5}$", aic_line5))

  expect_true(any(grepl("Pairwise Akaike (PL-AIC)", out_ns, fixed = TRUE)))
  expect_true(any(grepl(
    "Loglikelihood unrestricted model (H1)",
    out_ns,
    fixed = TRUE
  )))
})

#### fitMeasures() handles fit_measures, case, unknown names, baseline = FALSE, test = none, and fmin ####
local({
  keys <- c("cfi", "pl_aic")
  expect_identical(
    fitMeasures(fit_lsat, fit_measures = keys),
    fitMeasures(fit_lsat, keys)
  )
  expect_identical(
    fitMeasures(fit_lsat, toupper(keys)),
    fitMeasures(fit_lsat, keys)
  )
  fm <- suppressWarnings(fitMeasures(fit_lsat, c("chisq", "foo")))
  expect_true(is.na(fm[["foo"]]))
  expect_equal(
    as.numeric(fitMeasures(fit_lsat, "npar")),
    length(coef(fit_lsat))
  )

  fit_nb <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    baseline = FALSE,
    samplestats = FALSE
  )
  base <- c("baseline.chisq", "cfi", "tli.scaled")
  expect_silent(fm_nb <- fitMeasures(fit_nb, base))
  expect_equal(unclass(fm_nb), unclass(fitMeasures(fit_lsat, base)))

  fit_nt <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
  fm_sub <- fitMeasures(fit_nt, c("logl", "efp", "pl_aic", "pl_bic"))
  expect_true(all(is.finite(fm_sub)))
  expect_equal(unname(fm_sub["logl"]), as.numeric(logLik(fit_nt)))
  expect_equal(unname(fm_sub["pl_aic"]), stats::AIC(fit_nt))
  expect_equal(unname(fm_sub["pl_bic"]), stats::BIC(fit_nt))
  fm_all <- fitMeasures(fit_nt)
  expect_true(all(c("logl", "efp", "pl_aic", "pl_bic") %in% names(fm_all)))
  expect_equal(
    as.numeric(fitMeasures(fit_nt, "fmin")),
    -as.numeric(logLik(fit_nt)) / nobs(fit_nt),
    tolerance = 1e-10
  )
})

#### logLik(), AIC(), and BIC() return the pairwise log-likelihood and efp ####
local({
  ll <- logLik(fit_lsat)
  ll_val <- as.numeric(lavInspect(fit_lsat, "loglik"))
  expect_inherits(ll, "logLik")
  expect_equal(as.numeric(ll), ll_val)
  expect_equal(AIC(fit_lsat), -2 * ll_val + 2 * attr(ll, "df"))
  expect_equal(
    BIC(fit_lsat),
    -2 * ll_val + log(nobs(fit_lsat)) * attr(ll, "df")
  )
  expect_equal(
    logLik(pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "none", test = "none")),
    ll,
    tolerance = 1e-6
  )
  vars <- get_lavaanpl_internal(fit_lsat, "vars")
  expect_equal(attr(ll, "df"), sum(diag(solve(vars$H, vars$J))))
})
