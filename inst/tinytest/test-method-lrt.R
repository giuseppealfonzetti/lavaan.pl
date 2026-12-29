source("fixtures/helpers.R", local = TRUE)

fit_h0 <- pmlcfa(
  lsat_model,
  LSAT,
  std.lv = TRUE,
  test = "mean.var.adjusted"
)

#### anova() and lavTestLRT() order models, honor model_names, and validate options ####
local({
  fit_h1 <- pmlcfa(
    paste(lsat_model, "\ny1 ~~ y2"),
    LSAT,
    std.lv = TRUE,
    test = "mean.var.adjusted"
  )
  ours <- anova(fit_h1, fit_h0)
  expect_true(grepl("lavaan.pl", attr(ours, "heading"), fixed = TRUE))
  expect_equal(lavTestLRT(fit_h1, fit_h0), ours)
  expect_equal(rownames(ours), c("fit_h1", "fit_h0"))
  expect_equal(ours$PL_AIC, c(AIC(fit_h1), AIC(fit_h0)))
  expect_equal(ours$PL_BIC, c(BIC(fit_h1), BIC(fit_h0)))
  expect_true(ours[2, "Df diff"] > 0)
  expect_true(ours[2, "Chisq diff"] >= 0)
  expect_equal(lavaan::anova(fit_h1, fit_h0), ours)
  expect_false(grepl(
    "lavaan.pl",
    attr(lavaan::lavTestLRT(fit_h1, fit_h0), "heading"),
    fixed = TRUE
  ))

  named_lrt <- lavTestLRT(fit_h0, fit_h1, model.names = c("Nested", "Free"))
  expect_identical(rownames(named_lrt), c("Free", "Nested"))
  named_anova <- anova(fit_h1, fit_h0, model.names = c("Free", "Nested"))
  expect_identical(rownames(named_anova), c("Free", "Nested"))
  named_snake <- lavTestLRT(fit_h0, fit_h1, model_names = c("Nested", "Free"))
  expect_identical(rownames(named_snake), c("Free", "Nested"))

  expect_error(
    lavTestLRT(fit_h1, fit_h0, model.names = "OnlyOne"),
    class = "lavaanpl_args"
  )
  expect_error(
    lavTestLRT(
      fit_h1,
      fit_h0,
      model.names = c("A", "B"),
      model_names = c("A", "B")
    ),
    class = "lavaanpl_args"
  )
  expect_error(
    lavTestLRT(fit_h1, fit_h0, test = "satorra.bentler"),
    class = "lavaanpl_unsupported"
  )
})

#### lavTestLRT() works with test = none and normalises method names ####
local({
  m1 <- lsat_model
  m0 <- "eta =~ a*y1 + a*y2 + y3 + y4 + y5"
  f1 <- pmlcfa(m1, LSAT, test = "none")
  f0 <- pmlcfa(m0, LSAT, test = "none")
  lrt <- lavTestLRT(f1, f0)
  expect_true(is.data.frame(lrt))
  expect_true(is.finite(lrt[["Chisq diff"]][2]))
  expect_true(is.finite(lrt[["Pr(>Chisq)"]][2]))
  expect_identical(lavTestLRT(f1, f0, method = "mean.var.adjusted.plrt"), lrt)
  expect_identical(lavTestLRT(f1, f0, method = "MEAN_VAR_ADJUSTED_PLRT"), lrt)
})

#### Boundary nesting and pooled-vs-multigroup comparisons are refused ####
local({
  one <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    se = "none",
    test = "none"
  )
  two <- suppressWarnings(pmlcfa(
    "f1 =~ y1 + y2\nf2 =~ y3 + y4 + y5",
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    se = "none",
    test = "none"
  ))
  expect_error(
    lavTestLRT(two, one),
    "boundary",
    class = "lavaanpl_invalid_model"
  )

  pooled_data <- cbind(
    LSAT[1:300, ],
    g = rep(c("a", "b"), length.out = 300)
  )
  pooled <- pmlcfa(
    lsat_model,
    pooled_data,
    samplestats = FALSE,
    se = "none",
    test = "none"
  )
  grouped <- pmlcfa(
    lsat_model,
    pooled_data,
    group = "g",
    samplestats = FALSE,
    se = "none",
    test = "none"
  )
  expect_error(
    lavTestLRT(pooled, grouped),
    "group\\.equal",
    class = "lavaanpl_invalid_model"
  )
})

#### anova() and lavTestLRT() delegate for lm, single, plain lavaan, and mixed fits ####
local({
  smaller <- lm(mpg ~ wt, mtcars)
  larger <- lm(mpg ~ wt + hp, mtcars)
  expect_equal(lavaan.pl::anova(smaller, larger), stats::anova(smaller, larger))

  hs <- lavaan::HolzingerSwineford1939
  m1 <- "visual =~ x1 + x2 + x3 + x4"
  m0 <- "visual =~ a*x1 + a*x2 + x3 + x4"
  la1 <- lavaan::cfa(m1, hs)
  la0 <- lavaan::cfa(m0, hs)
  expect_identical(rownames(lavTestLRT(la1, la0)), c("la1", "la0"))

  expect_equal(lavTestLRT(fit_h0), lavaan::lavTestLRT(fit_h0))

  pl1 <- pmlcfa(m1, hs, ordered = FALSE)
  la0_mva <- lavaan::cfa(
    m0,
    hs,
    meanstructure = TRUE,
    test = "mean.var.adjusted"
  )
  expect_identical(
    rownames(suppressWarnings(lavTestLRT(pl1, la0_mva))),
    c("pl1", "la0_mva")
  )
})
