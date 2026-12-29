source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

twelve_items <- c(paste0("A", 1:4), paste0("C", 1:4), paste0("E", 1:4))
bfi_400 <- bfi_sample(twelve_items, 400)
three_factors <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nE =~ E1 + E2 + E3"

fit_stdlv <- pmlcfa(
  three_factors,
  bfi_400,
  std.lv = TRUE,
  control = lavaanpl_control("QN"),
  test = "none"
)

#### std.lv, marker identification, and higher-order equivalence ####
local({
  expect_inherits(fit_stdlv, "lavaan.pl")
  expect_inherits(coef(fit_stdlv), "lavaan.vector")
  expect_inherits(get_lavaanpl_internal(fit_stdlv), "lavaanpl_internal")

  fit_marker <- pmlcfa(
    three_factors,
    bfi_400,
    std.lv = FALSE,
    control = lavaanpl_control("QN"),
    test = "none"
  )
  expect_equal(
    as.numeric(logLik(fit_marker)),
    as.numeric(logLik(fit_stdlv)),
    tolerance = 1e-6
  )
  expect_equal(fitted(fit_marker), fitted(fit_stdlv), tolerance = 1e-3)

  fit_higher_order <- pmlsem(
    paste(three_factors, "\nG =~ A + C + E"),
    bfi_400,
    std.lv = TRUE,
    control = lavaanpl_control("QN"),
    se = "none",
    test = "none"
  )
  expect_equal(
    as.numeric(lavInspect(fit_higher_order, "loglik")),
    as.numeric(lavInspect(fit_stdlv, "loglik")),
    tolerance = 1e-8
  )
})

#### effect.coding = TRUE converges for ordinal and numeric models ####
local({
  fit_ec_ord <- pmlcfa(lsat_model, LSAT, effect.coding = TRUE, test = "none")
  expect_true(lavInspect(fit_ec_ord, "converged"))
  lam_ord <- lavTech(fit_ec_ord, "est")$lambda
  expect_equal(sum(lam_ord), nrow(lam_ord), tolerance = 1e-5)

  hs_model <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6"
  fit_ec_num <- pmlcfa(
    hs_model,
    lavaan::HolzingerSwineford1939,
    ordered = FALSE,
    effect.coding = TRUE,
    se = "none",
    test = "none"
  )
  expect_true(lavInspect(fit_ec_num, "converged"))
  lam_num <- lavTech(fit_ec_num, "est")$lambda
  expect_equal(colSums(lam_num), rep(3, 2), tolerance = 1e-5)
})

#### Fixed loadings, linear equalities, and positive variance-ratio constraints hold ####
local({
  fit <- pmlcfa(
    "A =~ -0.4*A1 + A2 + a*A3 + b*A4\nC =~ 0.6*C1 + C2 + C3 + C4\na == 0.5*b + 0.25",
    bfi_400,
    std.lv = TRUE,
    test = "none"
  )
  loadings <- lavTech(fit, "est")$lambda
  expect_equal(loadings[1, 1], -0.4)
  expect_equal(loadings[5, 2], 0.6)
  expect_equal(loadings[3, 1], 0.5 * loadings[4, 1] + 0.25, tolerance = 1e-6)

  fit_ratio <- pmlcfa(
    "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v1*A\nC ~~ v2*C\nv1 == 2*v2",
    bfi_400,
    std.lv = FALSE,
    test = "none"
  )
  expect_true(lavInspect(fit_ratio, "converged"))
  psi <- lavTech(fit_ratio, "est")$psi
  expect_equal(psi[1, 1], 2 * psi[2, 2], tolerance = 1e-6)
})

#### Group-wise modifiers such as c(a, a) are accepted ####
local({
  fit <- pmlcfa(
    "A =~ A1 + c(a, a)*A2 + A3 + c(0.5, 0.7)*A4",
    bfi_400,
    group = "gender",
    std.lv = TRUE,
    test = "none"
  )
  loadings <- lapply(
    lavTech(fit, "est", list_by_group = TRUE),
    function(x) x$lambda
  )
  expect_equal(c(loadings[[1]][4, 1], loadings[[2]][4, 1]), c(0.5, 0.7))
  expect_equal(loadings[[1]][2, 1], loadings[[2]][2, 1], tolerance = 1e-6)
  shared <- pmlcfa(
    "A =~ A1 + a*A2 + A3 + c(0.5, 0.7)*A4",
    bfi_400,
    group = "gender",
    std.lv = TRUE,
    test = "none"
  )
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(shared)))
})

#### Manifest-only (q == 0) models work under delta and theta ####
local({
  fit_delta <- lavaan.pl(
    "y1 ~~ y2",
    LSAT[, 1:2],
    ordered = TRUE,
    control = lavaanpl_control("QN")
  )
  fit_theta <- lavaan.pl(
    "y1 ~~ y2",
    LSAT[, 1:2],
    ordered = TRUE,
    parameterization = "theta",
    control = lavaanpl_control("QN")
  )
  expect_true(lavInspect(fit_delta, "converged"))
  expect_true(lavInspect(fit_theta, "converged"))
  expect_equal(
    coef(fit_delta)[["y1~~y2"]],
    coef(fit_theta)[["y1~~y2"]],
    tolerance = 1e-4
  )
})

#### Matrix input, syntax start(), and se = standard / first.order work ####
local({
  fit_mat <- pmlcfa(lsat_model, as.matrix(LSAT), std.lv = TRUE, test = "none")
  expect_inherits(fit_mat, "lavaan.pl")
  expect_true(lavInspect(fit_mat, "converged"))

  fit_pl <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
  expect_inherits(fit_pl, "lavaan.pl")
  expect_inherits(coef(fit_pl), "lavaan.vector")
  expect_inherits(get_lavaanpl_internal(fit_pl), "lavaanpl_internal")

  fit_ustart <- pmlcfa(
    "eta =~ start(0.9)*y1 + y2 + y3 + y4 + y5",
    LSAT,
    std.lv = TRUE,
    test = "none"
  )
  expect_false(identical(
    get_lavaanpl_internal(fit_ustart, "init"),
    get_lavaanpl_internal(fit_pl, "init")
  ))
  expect_equal(coef(fit_ustart), coef(fit_pl), tolerance = 1e-4)

  f_std <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "standard",
    test = "none"
  )
  f_fo <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "first.order",
    test = "none"
  )
  expect_true(all(is.finite(parameterEstimates(f_std)$se)))
  expect_true(all(is.finite(parameterEstimates(f_fo)$se)))
  expect_false(isTRUE(all.equal(
    parameterEstimates(fit_pl)$se,
    parameterEstimates(f_std)$se
  )))
  expect_false(isTRUE(all.equal(
    parameterEstimates(fit_pl)$se,
    parameterEstimates(f_fo)$se
  )))
})

#### samplestats = FALSE gives the same fit across single, multigroup, and marker models ####
local({
  for (group in list(NULL, "gender")) {
    full <- pmlcfa(
      "A =~ A1 + A2 + A3 + A4",
      bfi_400,
      std.lv = TRUE,
      group = group,
      test = "none"
    )
    fast <- pmlcfa(
      "A =~ A1 + A2 + A3 + A4",
      bfi_400,
      std.lv = TRUE,
      group = group,
      samplestats = FALSE,
      test = "none"
    )
    lbl <- if (is.null(group)) "single-group" else "multigroup"
    expect_equal(coef(fast), coef(full), info = lbl)
    expect_equal(vcov(fast), vcov(full), info = lbl)
    expect_equal(logLik(fast), logLik(full), info = lbl)
    ll <- lavInspect(full, "loglik")
    expect_equal(length(ll), lavInspect(full, "ngroups"), info = lbl)
    expect_equal(sum(ll), as.numeric(logLik(full)), info = lbl)
  }

  full_m <- pmlcfa(lsat_model, LSAT, test = "none")
  fast_m <- pmlcfa(lsat_model, LSAT, samplestats = FALSE, test = "none")
  expect_equal(coef(fast_m), coef(full_m))
  expect_equal(vcov(fast_m), vcov(full_m))
})

#### pmlgrowth() fits ordinal latent growth models ####
local({
  gd <- lavaan::Demo.growth
  for (tm in paste0("t", 1:4)) {
    gd[[tm]] <- ordered(findInterval(gd[[tm]], c(-1, 1, 3)))
  }
  growth_syntax <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4
t1 | a*t1 + b*t2 + c*t3
t2 | a*t1 + b*t2 + c*t3
t3 | a*t1 + b*t2 + c*t3
t4 | a*t1 + b*t2 + c*t3
i ~ 0*1"
  fit_g <- pmlgrowth(growth_syntax, gd, test = "none")
  expect_inherits(fit_g, "lavaan.pl")
  expect_true(lavInspect(fit_g, "converged"))
  expect_true(all(is.finite(coef(fit_g))))
  expect_true(is.finite(as.numeric(logLik(fit_g))))
  expect_true(any(grepl(
    "lavaan.pl",
    capture.output(summary(fit_g)),
    fixed = TRUE
  )))
})

#### Clustered models default to robust.cluster SE and clustered PLRT ####
local({
  lsat_cl <- cbind(LSAT, cl = rep(1:50, each = 20))
  fit_cl <- pmlcfa(lsat_model, lsat_cl, std.lv = TRUE, cluster = "cl")
  expect_true(lavInspect(fit_cl, "converged"))
  expect_identical(lavInspect(fit_cl, "options")$se, "robust.cluster")
  expect_true("mean.var.adjusted" %in% names(lavInspect(fit_cl, "test")))

  fit_cl_explicit <- pmlcfa(
    lsat_model,
    lsat_cl,
    std.lv = TRUE,
    cluster = "cl",
    se = "robust.cluster",
    test = "mean.var.adjusted"
  )
  expect_equal(coef(fit_cl_explicit), coef(fit_cl))
  expect_equal(vcov(fit_cl_explicit), vcov(fit_cl))
  expect_equal(
    fitMeasures(
      fit_cl_explicit,
      c("chisq.scaled", "df.scaled", "pvalue.scaled")
    ),
    fitMeasures(fit_cl, c("chisq.scaled", "df.scaled", "pvalue.scaled"))
  )

  if (at_home()) {
    lav_cl <- lavaan::cfa(
      lsat_model,
      lsat_cl,
      ordered = TRUE,
      estimator = "PML",
      std.lv = TRUE,
      cluster = "cl"
    )
    expect_equal(
      parameterEstimates(fit_cl)$se,
      lavaan::parameterEstimates(lav_cl)$se,
      tolerance = 1e-3
    )
    expect_equal(
      as.numeric(fitMeasures(
        fit_cl,
        c("chisq.scaled", "df.scaled", "pvalue.scaled")
      )),
      as.numeric(lavaan::fitMeasures(
        lav_cl,
        c("chisq.scaled", "df.scaled", "pvalue.scaled")
      )),
      tolerance = 1e-3
    )
  }
})

#### control selects QN, SA, or SA-QN and reports it in show() and summary() ####
local({
  fits <- list(
    `SA-QN` = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control("SA-QN", pairs_per_iteration = 4),
      test = "none"
    ),
    SA = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control(
        "SA",
        pairs_per_iteration = 4,
        average_iterations = 50
      ),
      test = "none"
    ),
    QN = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control("QN"),
      test = "none"
    )
  )
  for (method in names(fits)) {
    expect_identical(
      get_lavaanpl_internal(fits[[method]], "method"),
      method,
      info = method
    )
    expect_identical(
      lavInspect(fits[[method]], "options")$optim.method,
      "nlminb",
      info = method
    )
    s <- summary(fits[[method]])
    expect_identical(s$header$optim.method, method, info = method)
    expect_true(
      any(grepl(method, capture.output(print(s)), fixed = TRUE)),
      info = method
    )
    expect_true(
      any(grepl(
        method,
        capture.output(show(fits[[method]])),
        fixed = TRUE
      )),
      info = method
    )
  }
  expect_identical(
    get_lavaanpl_internal(fits$SA, "control")$average_iterations,
    50L
  )
  expect_equal(
    unname(coef(fits$`SA-QN`)),
    unname(coef(fits$QN)),
    tolerance = 1e-4
  )
})
