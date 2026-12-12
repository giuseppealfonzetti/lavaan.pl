#### summary() keeps lavaan's inference ####
local({
  fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
  out <- capture.output(summary(fit, standardized = TRUE))
  plain <- as(fit, "lavaan")
  plain@Options$optim.method <- get_lavaanpl_internal(fit, "method")
  plain_out <- capture.output(lavaan::summary(plain, standardized = TRUE))
  expect_true(startsWith(
    out[1],
    paste("lavaan.pl", get_lavaanpl_internal(fit, "version"))
  ))
  expect_true(any(grepl("Std.Err", out, fixed = TRUE)))
  expect_equal(out[-1], plain_out[-1])
  no_hdr <- capture.output(summary(fit, header = FALSE))
  expect_false(any(startsWith(no_hdr, "lavaan.pl")))
})

#### fitMeasures() and summary(fit.measures = TRUE) work with samplestats = FALSE ####
local({
  syntax <- "eta =~ y1 + y2 + y3 + y4 + y5"
  fit_full <- pmlcfa(syntax, LSAT, std.lv = TRUE)
  fit_ns <- pmlcfa(syntax, LSAT, std.lv = TRUE, samplestats = FALSE)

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
    as.numeric(fitMeasures(fit_full, keys)),
    tolerance = 1e-6
  )

  mg_syntax <- "A =~ A1 + A2 + A3 + A4"
  mg_data <- as.data.frame(bfi)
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
    syntax,
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    test = "none"
  )
  expect_inherits(fitMeasures(fit_ns_notest), "lavaan.vector")
  out_notest <- capture.output(summary(fit_ns_notest, fit.measures = TRUE))
  expect_true(length(out_notest) > 0L)

  # summary(..., fit.measures = TRUE) shows pairwise loglikelihood and PL-AIC/BIC
  s_full <- summary(fit_full, fit.measures = TRUE)
  expect_equal(
    as.numeric(s_full$fit[c(
      "logl",
      "unrestricted.logl",
      "efp",
      "pl_aic",
      "pl_bic"
    )]),
    as.numeric(fitMeasures(
      fit_full,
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

  # nd argument is respected
  out_nd4 <- capture.output(summary(fit_full, fit.measures = TRUE, nd = 4L))
  aic_line <- out_nd4[grepl("Pairwise Akaike (PL-AIC)", out_nd4, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{4}$", aic_line))

  out_nd5 <- capture.output(print(s_full, nd = 5L))
  aic_line5 <- out_nd5[grepl("Pairwise Akaike (PL-AIC)", out_nd5, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{5}$", aic_line5))

  # samplestats = FALSE also renders the pairwise IC block cleanly
  expect_true(any(grepl("Pairwise Akaike (PL-AIC)", out_ns, fixed = TRUE)))
  expect_true(any(grepl(
    "Loglikelihood unrestricted model (H1)",
    out_ns,
    fixed = TRUE
  )))

  # summary(..., fit.measures = TRUE) shows pairwise loglikelihood and PL-AIC/BIC
  s_full <- summary(fit_full, fit.measures = TRUE)
  expect_equal(
    as.numeric(s_full$fit[c(
      "logl",
      "unrestricted.logl",
      "efp",
      "pl_aic",
      "pl_bic"
    )]),
    as.numeric(fitMeasures(
      fit_full,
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

  # nd argument is respected
  out_nd4 <- capture.output(summary(fit_full, fit.measures = TRUE, nd = 4L))
  aic_line <- out_nd4[grepl("Pairwise Akaike (PL-AIC)", out_nd4, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{4}$", aic_line))

  out_nd5 <- capture.output(print(s_full, nd = 5L))
  aic_line5 <- out_nd5[grepl("Pairwise Akaike (PL-AIC)", out_nd5, fixed = TRUE)]
  expect_true(grepl("\\.[0-9]{5}$", aic_line5))

  # samplestats = FALSE also renders the pairwise IC block cleanly
  expect_true(any(grepl("Pairwise Akaike (PL-AIC)", out_ns, fixed = TRUE)))
  expect_true(any(grepl(
    "Loglikelihood unrestricted model (H1)",
    out_ns,
    fixed = TRUE
  )))
})

#### fitMeasures(): fit_measures, case, unknown names, baseline = FALSE ####
local({
  syntax <- "eta =~ y1 + y2 + y3 + y4 + y5"
  fit <- pmlcfa(syntax, LSAT, std.lv = TRUE)
  keys <- c("cfi", "pl_aic")
  expect_identical(
    fitMeasures(fit, fit_measures = keys),
    fitMeasures(fit, keys)
  )
  expect_identical(fitMeasures(fit, toupper(keys)), fitMeasures(fit, keys))
  fm <- suppressWarnings(fitMeasures(fit, c("chisq", "foo")))
  expect_true(is.na(fm[["foo"]]))
  fit_nb <- pmlcfa(
    syntax,
    LSAT,
    std.lv = TRUE,
    baseline = FALSE,
    samplestats = FALSE
  )
  base <- c("baseline.chisq", "cfi", "tli.scaled")
  expect_silent(fm_nb <- fitMeasures(fit_nb, base))
  expect_equal(unclass(fm_nb), unclass(fitMeasures(fit, base)))
})
