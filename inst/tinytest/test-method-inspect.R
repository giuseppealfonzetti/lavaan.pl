source("fixtures/helpers.R", local = TRUE)

con_model <- "eta =~ a*y1 + a*y2 + y3 + y4 + y5"
fit_lsat <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
fit_con <- pmlcfa(con_model, LSAT, std.lv = TRUE, test = "none")

#### lavInspect() and lavTech() are re-exported from lavaan ####
local({
  expect_identical(lavaan.pl::lavInspect, lavaan::lavInspect)
  expect_identical(lavaan.pl::lavTech, lavaan::lavTech)
})

#### lavInspect() / lavTech() / inspect() compute gradient and information via the engine ####
local({
  fit_step <- suppressWarnings(pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    control = lavaanpl_control("QN", maxeval = 1L),
    se = "none",
    test = "none"
  ))
  g_pl <- lavInspect(fit_step, "gradient")
  expect_identical(names(g_pl), names(coef(fit_step)))
  expect_inherits(g_pl, "lavaan.vector")
  expect_equal(
    as.numeric(lavaan::inspect(fit_step, "gradient")),
    as.numeric(g_pl),
    tolerance = 1e-12
  )
  g_plain <- lavInspect(fit_step, "gradient", add_class = FALSE)
  expect_identical(class(g_plain), "numeric")
  expect_identical(names(g_plain), names(coef(fit_step)))
  g_nolab <- lavInspect(fit_step, "gradient", add.labels = FALSE)
  expect_null(names(g_nolab))

  fit_con_ns <- pmlcfa(
    con_model,
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    test = "none"
  )
  keys <- c("information.observed", "first.order", "hessian")
  for (key in keys) {
    m_pl <- lavInspect(fit_con, key)
    m_ns <- lavInspect(fit_con_ns, key)
    expect_equal(unclass(m_ns), unclass(m_pl), tolerance = 1e-10, info = key)
    expect_equal(
      unclass(lavaan::inspect(fit_con, key)),
      unclass(m_pl),
      tolerance = 1e-12,
      info = key
    )
    expect_equal(
      lavTech(fit_con, key),
      unname(unclass(m_pl)),
      tolerance = 1e-12,
      info = key
    )
  }

  for (pair in list(
    c("information_observed", "information.observed"),
    c("first_order", "first.order"),
    c("inverted_information_observed", "inverted.information.observed")
  )) {
    expect_identical(
      lavInspect(fit_con_ns, pair[1]),
      lavInspect(fit_con_ns, pair[2]),
      info = pair[1]
    )
  }
  expect_identical(
    lavTech(fit_con_ns, "INFORMATION_FIRST_ORDER"),
    lavTech(fit_con_ns, "information.first.order")
  )

  h_tech <- lavTech(fit_con, "hessian", add_labels = TRUE)
  expect_identical(rownames(h_tech), names(coef(fit_con)))
  expect_identical(class(h_tech), c("matrix", "array"))
  h_dot <- lavTech(fit_con, "hessian", add.labels = TRUE, add.class = TRUE)
  expect_identical(rownames(h_dot), names(coef(fit_con)))
  expect_inherits(h_dot, "lavaan.matrix.symmetric")
  expect_null(rownames(lavInspect(fit_con, "est", add.labels = FALSE)$lambda))
  expect_identical(
    colnames(lavTech(fit_con, "est", add_labels = TRUE)$lambda),
    "eta"
  )
  expect_error(
    lavInspect(fit_con, "hessian", add_labels = TRUE, add.labels = FALSE),
    class = "lavaanpl_args"
  )
  expect_error(
    lavTech(fit_con, "est", add_class = TRUE, add.class = FALSE),
    class = "lavaanpl_args"
  )

  for (what in c(
    "information.expected",
    "information_expected",
    "inverted_information_expected"
  )) {
    expect_error(
      lavInspect(fit_con, what),
      class = "lavaanpl_unsupported",
      info = what
    )
  }
  for (what in c("vcov", "vcov.std.all", "vcov_std_all")) {
    expect_error(
      lavTech(fit_step, what),
      class = "lavaanpl_unsupported",
      info = what
    )
  }
  expect_true(is.matrix(lavInspect(fit_con, "vcov")))

  if (at_home()) {
    g_lav <- lavaan::lavInspect(as(fit_step, "lavaan"), "gradient")
    expect_equal(as.numeric(g_pl), as.numeric(g_lav), tolerance = 1e-6)
    for (key in keys) {
      m_pl <- lavTech(fit_con, key)
      m_lav <- lavaan::lavTech(as(fit_con, "lavaan"), key)
      expect_equal(m_pl, m_lav, tolerance = 1e-5, info = key)
    }
  }
})

#### Numerical and analytic observed information agree (unconstrained and constrained) ####
local({
  fit_numeric <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    estimator.args = list(computevar_numderiv = TRUE)
  )
  expect_equal(
    lavTech(fit_lsat, "inverted.information.observed"),
    lavTech(fit_numeric, "inverted.information.observed"),
    tolerance = 1e-5
  )

  con_numeric <- pmlcfa(
    con_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    estimator.args = list(computevar_numderiv = TRUE)
  )
  info_analytic <- lavTech(fit_con, "information.observed")
  info_numeric <- lavTech(con_numeric, "information.observed")
  expect_equal(info_numeric, info_analytic, tolerance = 1e-5)
  expect_false(isTRUE(all.equal(
    info_numeric,
    info_analytic,
    tolerance = 1e-12
  )))
})

#### lavScores() handles unconstrained, constrained, empty-case, and delegated fits ####
local({
  sc <- lavScores(fit_lsat)
  expect_equal(dim(sc), c(nrow(LSAT), length(coef(fit_lsat))))
  expect_true(max(abs(colSums(sc))) / nobs(fit_lsat) < 1e-4)
  expect_identical(lavScores(fit_lsat, ignore_constraints = TRUE), sc)

  expect_error(
    lavScores(fit_lsat, scaling = TRUE),
    class = "lavaanpl_unsupported"
  )
  expect_error(
    lavScores(fit_lsat, foo = 1),
    "Unsupported",
    class = "lavaanpl_unsupported"
  )

  fit_non_simple <- pmlcfa(
    "eta =~ a*y1 + b*y2 + c*y3 + y4 + y5\na == 0.5*b + 0.25*c",
    LSAT,
    std.lv = TRUE,
    test = "none"
  )
  expect_error(
    lavScores(fit_non_simple),
    "ignore_constraints",
    class = "lavaanpl_unsupported"
  )
  sc_ns <- lavScores(fit_non_simple, ignore_constraints = TRUE)
  expect_equal(dim(sc_ns), c(nrow(LSAT), length(coef(fit_non_simple))))

  expect_error(
    lavScores(fit_con, remove_duplicated = FALSE),
    class = "lavaanpl_unsupported"
  )
  sc_red <- lavScores(fit_con)
  sc_full <- lavScores(
    fit_con,
    remove_duplicated = FALSE,
    ignore_constraints = TRUE
  )
  expect_equal(ncol(sc_red), ncol(sc_full) - 1L)

  lsat_empty <- LSAT[1:200, ]
  lsat_empty[c(5L, 9L), ] <- NA
  fit_emp <- pmlcfa(
    lsat_model,
    lsat_empty,
    std.lv = TRUE,
    missing = "pairwise",
    test = "none"
  )
  expect_equal(nrow(lavScores(fit_emp)), 198L)
  expect_equal(nrow(lavScores(fit_emp, remove_empty_cases = FALSE)), 200L)

  fit_lav <- lavaan::cfa(
    "visual =~ x1 + x2 + x3",
    lavaan::HolzingerSwineford1939
  )
  expect_equal(unclass(lavScores(fit_lav)), unclass(lavaan::lavScores(fit_lav)))
})

#### lavInspect() and lavScores() match live lavaan PML fits ####
if (at_home()) {
  local({
    fit_lav <- lavaan::cfa(
      lsat_model,
      LSAT,
      ordered = TRUE,
      std.lv = TRUE,
      estimator = "PML"
    )
    sc_pl <- lavScores(fit_lsat)
    sc_lav <- lavaan::lavScores(fit_lav)
    expect_equal(dim(sc_pl), dim(sc_lav))
    expect_equal(unname(sc_pl), unname(sc_lav), tolerance = 1e-4)

    for (key in c(
      "information.observed",
      "first.order",
      "inverted.information"
    )) {
      expect_equal(
        lavTech(fit_lsat, key),
        lavaan::lavTech(fit_lav, key),
        tolerance = 1e-4,
        info = key
      )
    }

    set.seed(1)
    items <- c(paste0("A", 1:3), paste0("C", 1:3), "gender")
    d <- bfi[sample(nrow(bfi), 600), items]
    d[c(5, 9), 1:6] <- NA
    mod <- "fa =~ A1 + A2 + A3\nfc =~ C1 + C2 + C3"
    args <- list(
      mod,
      d,
      group = "gender",
      group.equal = "loadings",
      missing = "pairwise"
    )
    fit_mg_pl <- do.call(pmlcfa, args)
    fit_mg_lav <- do.call(
      lavaan::cfa,
      c(args, ordered = TRUE, estimator = "PML")
    )
    expect_equal(
      unname(lavScores(fit_mg_pl)),
      unname(
        lavaan::lavScores(fit_mg_lav, remove_empty_cases = FALSE)[-c(5, 9), ]
      ),
      tolerance = 1e-4
    )
    full <- list(
      remove_duplicated = FALSE,
      ignore_constraints = TRUE,
      remove_empty_cases = FALSE
    )
    expect_equal(
      do.call(lavScores, c(list(fit_mg_pl), full)),
      do.call(lavaan::lavScores, c(list(fit_mg_lav), full)),
      tolerance = 1e-4
    )
  })
}
