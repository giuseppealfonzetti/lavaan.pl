bfi_sample <- as.data.frame(bfi)
three_factors <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nE =~ E1 + E2 + E3"

#### anova() and lavTestLRT() use lavaan.pl:::compute_plrt() ####
local({
  fit_h0 <- pmlcfa(
    three_factors,
    bfi_sample,
    std.lv = TRUE,
    test = "mean.var.adjusted"
  )
  fit_h1 <- pmlcfa(
    paste(three_factors, "\nA1 ~~ C1"),
    bfi_sample,
    std.lv = TRUE,
    test = "mean.var.adjusted"
  )
  ours <- anova(fit_h1, fit_h0)
  expect_true(grepl("lavaan.pl", attr(ours, "heading"), fixed = TRUE))
  expect_equal(lavTestLRT(fit_h1, fit_h0), ours)
  expect_equal(rownames(ours), c("fit_h1", "fit_h0"))
  expect_equal(ours$PL_AIC, c(AIC(fit_h1), AIC(fit_h0)))
  expect_equal(ours$PL_BIC, c(BIC(fit_h1), BIC(fit_h0)))
  expect_equal(lavaan::anova(fit_h1, fit_h0), ours)
  expect_false(grepl(
    "lavaan.pl",
    attr(lavaan::lavTestLRT(fit_h1, fit_h0), "heading"),
    fixed = TRUE
  ))

  # model.names works in both lavTestLRT() and anova() and follows npar ordering
  named_lrt <- lavTestLRT(fit_h0, fit_h1, model.names = c("Nested", "Free"))
  expect_identical(rownames(named_lrt), c("Free", "Nested"))
  named_anova <- anova(fit_h1, fit_h0, model.names = c("Free", "Nested"))
  expect_identical(rownames(named_anova), c("Free", "Nested"))

  # Wrong-length model.names raises lavaanpl_args
  err <- tryCatch(
    lavTestLRT(fit_h1, fit_h0, model.names = "OnlyOne"),
    error = function(e) e
  )
  expect_inherits(err, "lavaanpl_args")

  named_snake <- lavTestLRT(fit_h0, fit_h1, model_names = c("Nested", "Free"))
  expect_identical(rownames(named_snake), c("Free", "Nested"))
  expect_inherits(
    tryCatch(
      lavTestLRT(fit_h1, fit_h0, test = "satorra.bentler"),
      error = function(e) e
    ),
    "lavaanpl_unsupported"
  )
})

#### lavTestLRT() keeps names on delegation and canonicalises method ####
local({
  m1 <- "f =~ y1 + y2 + y3 + y4 + y5"
  m0 <- "f =~ a*y1 + a*y2 + y3 + y4 + y5"
  la1 <- lavaan::cfa(m1, LSAT, ordered = TRUE, estimator = "PML")
  la0 <- lavaan::cfa(m0, LSAT, ordered = TRUE, estimator = "PML")
  expect_identical(
    rownames(suppressWarnings(lavTestLRT(la1, la0))),
    c("la1", "la0")
  )

  f1 <- pmlcfa(m1, LSAT, test = "none")
  f0 <- pmlcfa(m0, LSAT, test = "none")
  expect_identical(
    lavTestLRT(f1, f0, method = "mean.var.adjusted.plrt"),
    lavTestLRT(f1, f0)
  )
})
