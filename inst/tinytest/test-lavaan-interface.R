#### Data and models ####
lsat_model <- "eta =~ y1 + y2 + y3 + y4 + y5"
three_factors <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nE =~ E1 + E2 + E3"
twelve_items <- c(paste0("A", 1:4), paste0("C", 1:4), paste0("E", 1:4))
bfi_sample <- as.data.frame(bfi)
for (item in twelve_items) {
  bfi_sample[[item]] <- ordered(bfi_sample[[item]])
}
set.seed(1)
bfi_sample <- bfi_sample[complete.cases(bfi_sample[, twelve_items]), ][
  sample(2000, 800),
]
three_factors_four_items <- "A =~ A1 + A2 + A3 + A4\nC =~ C1 + C2 + C3 + C4\nE =~ E1 + E2 + E3 + E4"

#### pmlcfa() returns a lavaan.pl object for binary and ordinal items ####
local({
  for (fit in list(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE),
    pmlcfa(three_factors, bfi, std.lv = TRUE)
  )) {
    expect_inherits(fit, "lavaan.pl")
    expect_inherits(coef(fit), "lavaan.vector")
    expect_inherits(get_lavaanpl_internal(fit), "lavaanpl_internal")
  }
})

#### Integer items are ordinal by default, and items that look continuous are rejected ####
local({
  integers <- as.data.frame(lapply(LSAT, function(x) as.integer(x) - 1L))
  expect_equal(
    coef(pmlcfa(lsat_model, integers, std.lv = TRUE)),
    coef(pmlcfa(lsat_model, LSAT, std.lv = TRUE))
  )
  continuous <- replace(integers, "y1", list(integers$y1 + 0.5))
  expect_error(
    pmlcfa(lsat_model, continuous, std.lv = TRUE),
    "non-integer values or more than 10 categories"
  )
  many <- replace(integers, "y1", list(rep(0:11, length.out = nrow(integers))))
  expect_error(pmlcfa(lsat_model, many, std.lv = TRUE), "y1 would be ordinal")
  expect_inherits(
    pmlcfa(
      lsat_model,
      continuous,
      std.lv = TRUE,
      ordered = c("y2", "y3", "y4", "y5")
    ),
    "lavaan.pl"
  )
})

#### Estimators other than PML are left to lavaan ####
local({
  expect_error(pmlcfa(lsat_model, LSAT, estimator = "DWLS"), "lavaan::cfa")
  expect_error(pmlsem(lsat_model, LSAT, estimator = "DWLS"), "lavaan::sem")
  expect_error(
    pmlgrowth(lsat_model, LSAT, estimator = "DWLS"),
    "lavaan::growth"
  )
  expect_inherits(
    get_lavaanpl_internal(pmlcfa(
      lsat_model,
      LSAT,
      estimator = "PML",
      se = "none"
    )),
    "lavaanpl_internal"
  )
})

#### std.lv gives the same fit ####
local({
  fit_marker <- pmlcfa(
    three_factors,
    bfi,
    std.lv = FALSE,
    control = lavaanpl_control("QN")
  )
  fit_stdlv <- pmlcfa(
    three_factors,
    bfi,
    std.lv = TRUE,
    control = lavaanpl_control("QN")
  )
  expect_equal(
    get_lavaanpl_internal(fit_marker, "num_fit")$value,
    get_lavaanpl_internal(fit_stdlv, "num_fit")$value
  )
  expect_equal(fitted(fit_marker), fitted(fit_stdlv), tolerance = 1e-3)
})

#### SA is selected through control ####
local({
  fit <- suppressWarnings(pmlcfa(
    three_factors,
    bfi,
    std.lv = TRUE,
    control = lavaanpl_control("SA"),
    se = "none"
  ))
  expect_inherits(fit, "lavaan.pl")
  expect_identical(get_lavaanpl_internal(fit, "method"), "SA")
})

#### Fixed loadings and equality constraints are honoured ####
local({
  fit <- pmlcfa(
    "A =~ -0.4*A1 + A2 + a*A3 + b*A4 + c*A5\nC =~ 0.6*C1 + C2 + C3 + C4 + C5\na == 0.5*b + 0.25*c",
    bfi,
    std.lv = TRUE
  )
  loadings <- lavaan::lavInspect(fit, "est")$lambda
  expect_equal(loadings[1, 1], -0.4)
  expect_equal(loadings[6, 2], 0.6)
  expect_equal(loadings[3, 1], 0.5 * loadings[4, 1] + 0.25 * loadings[5, 1])
})

#### Group-wise modifiers such as c(a, a) are accepted ####
local({
  fit <- pmlcfa(
    "A =~ A1 + c(a, a)*A2 + A3 + c(0.5, 0.7)*A4",
    bfi_sample,
    group = "gender",
    std.lv = TRUE
  )
  loadings <- lapply(lavaan::lavInspect(fit, "est"), function(x) x$lambda)
  expect_equal(c(loadings[[1]][4, 1], loadings[[2]][4, 1]), c(0.5, 0.7))
  expect_equal(loadings[[1]][2, 1], loadings[[2]][2, 1])
  shared <- pmlcfa(
    "A =~ A1 + a*A2 + A3 + c(0.5, 0.7)*A4",
    bfi_sample,
    group = "gender",
    std.lv = TRUE
  )
  expect_equal(fit@optim$logl, shared@optim$logl)
})

#### update() refits with lavaan.pl ####
local({
  fit <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)
  fit_no_se <- update(fit, se = "none")
  fit_four_items <- update(fit, model = "eta =~ y1 + y2 + y3 + y4")
  expect_identical(lavaan::lavInspect(fit_no_se, "options")$se, "none")
  expect_error(
    lavaan::lavInspect(fit_no_se, "vcov"),
    class = "lavaanpl_unsupported"
  )
  expect_error(
    lavaan::lavTech(fit_no_se, "vcov.std.all"),
    class = "lavaanpl_unsupported"
  )
  expect_true(is.matrix(lavaan::lavInspect(fit, "vcov")))
  expect_inherits(get_lavaanpl_internal(fit_no_se), "lavaanpl_internal")
  expect_equal(length(coef(fit_four_items)), 8)
  expect_inherits(get_lavaanpl_internal(fit_four_items), "lavaanpl_internal")
})

#### Numerical and analytic standard errors agree ####
local({
  fit_analytic <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)
  fit_numeric <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    estimator.args = list(computevar_numderiv = TRUE)
  )
  expect_equal(
    lavaan::lavInspect(fit_analytic, "inverted.information.observed"),
    lavaan::lavInspect(fit_numeric, "inverted.information.observed"),
    tolerance = 1e-5
  )
  con_model <- "eta =~ a*y1 + a*y2 + y3 + y4 + y5"
  con_analytic <- pmlcfa(con_model, LSAT, std.lv = TRUE)
  con_numeric <- pmlcfa(
    con_model,
    LSAT,
    std.lv = TRUE,
    estimator.args = list(computevar_numderiv = TRUE)
  )
  info_analytic <- lavaan::lavInspect(con_analytic, "information.observed")
  info_numeric <- lavaan::lavInspect(con_numeric, "information.observed")
  expect_equal(info_numeric, info_analytic, tolerance = 1e-5)
  expect_false(isTRUE(
    all.equal(info_numeric, info_analytic, tolerance = 1e-12)
  ))
  if (at_home()) {
    expect_equal(
      attr(fit_analytic@vcov$vcov, "E.inv"),
      attr(fit_numeric@vcov$vcov, "E.inv"),
      tolerance = 1e-5
    )
  }
})

#### pmlcfa() validates the control arguments ####
local({
  expect_error(
    pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = list(ctrl = list(maxeval = 5))
    ),
    "lavaanpl_control"
  )
  expect_error(
    pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      estimator.args = list(method = "SA")
    ),
    "lavaanpl_control"
  )
  expect_error(
    pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      estimator.args = list(init = 1)
    ),
    "Unsupported `estimator.args`: init"
  )
  expect_warning(
    fit <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      se = "none",
      control = lavaanpl_control("QN", maxeval = 5)
    ),
    "ucminf stopped"
  )
  expect_true(get_lavaanpl_internal(fit, "num_fit")$info[["neval"]] <= 5)
})

#### Unsupported models are rejected ####
local({
  bfi_weighted <- data.frame(bfi, w = 1)
  expect_error(
    pmlcfa("A =~ A1 + a*A2 + A3\nC =~ C1 + C2 + C3\na > 2", bfi, std.lv = TRUE),
    "Inequality constraints"
  )
  expect_error(
    pmlcfa(
      "A =~ A1 + a*A2 + b*A3\nC =~ C1 + C2 + C3\na > b",
      bfi,
      std.lv = TRUE
    ),
    "Inequality constraints"
  )
  expect_error(
    pmlcfa(three_factors, bfi, std.lv = TRUE, bounds = "standard"),
    "bounds"
  )
  expect_error(pmlcfa(
    three_factors,
    bfi,
    std.lv = TRUE,
    missing = "doubly.robust"
  ))
  expect_error(
    pmlcfa(
      three_factors,
      bfi_weighted,
      std.lv = TRUE,
      sampling.weights = "w",
      sampling.weights.normalization = "none"
    ),
    "normalization"
  )
  expect_error(
    pmlcfa(
      "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v*A\nA ~~ c*C\nc == v",
      bfi,
      std.lv = FALSE
    ),
    "covariances and variances"
  )
  expect_error(
    pmlcfa(
      "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v1*A\nC ~~ v2*C\nv1 == v2 + 0.5",
      bfi,
      std.lv = FALSE
    ),
    "variances"
  )
  expect_error(
    pmlcfa("A =~ A1 + a*A2 + A3\nA1 | t*t1\na == t", bfi, std.lv = TRUE),
    "must not involve other parameters"
  )
})

#### A just-identified higher-order factor reproduces the correlated factors ####
local({
  fit_correlated <- pmlcfa(
    three_factors_four_items,
    bfi_sample,
    std.lv = TRUE,
    control = lavaanpl_control("QN")
  )
  fit_higher_order <- pmlsem(
    paste(three_factors_four_items, "\nG =~ A + C + E"),
    bfi_sample,
    std.lv = TRUE,
    control = lavaanpl_control("QN")
  )
  expect_equal(
    as.numeric(lavaan::lavInspect(fit_higher_order, "loglik")),
    as.numeric(lavaan::lavInspect(fit_correlated, "loglik")),
    tolerance = 1e-8
  )
})

#### A residual covariance improves the fit in a nested test ####
local({
  fit_correlated <- pmlcfa(
    three_factors_four_items,
    bfi_sample,
    std.lv = TRUE,
    test = "mean.var.adjusted"
  )
  fit_residual <- pmlcfa(
    paste(three_factors_four_items, "\nA1 ~~ A2"),
    bfi_sample,
    std.lv = TRUE,
    test = "mean.var.adjusted"
  )
  difference <- lavTestLRT(fit_residual, fit_correlated)
  expect_true(difference[2, "Df diff"] > 0)
  expect_true(difference[2, "Chisq diff"] > 0)
})

#### control selects the algorithm, which is shown by lavaan ####
local({
  fits <- list(
    `SA-QN` = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control("SA-QN")
    ),
    SA = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control("SA")
    ),
    QN = pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      control = lavaanpl_control("QN")
    )
  )
  for (method in names(fits)) {
    expect_identical(get_lavaanpl_internal(fits[[method]], "method"), method)
    expect_identical(
      lavaan::lavInspect(fits[[method]], "options")$optim.method,
      "nlminb"
    )
    expect_true(any(grepl(
      method,
      capture.output(summary(fits[[method]])),
      fixed = TRUE
    )))
    expect_true(any(grepl(
      method,
      capture.output(show(fits[[method]])),
      fixed = TRUE
    )))
    expect_identical(summary(fits[[method]])$header$optim.method, method)
  }
  unfitted <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    control = lavaanpl_control("QN"),
    do.fit = FALSE
  )
  expect_identical(unfitted@Options$optim.method, "nlminb")
  expect_true(any(grepl("QN", capture.output(show(unfitted)), fixed = TRUE)))
  expect_identical(summary(unfitted)$header$optim.method, "QN")
  expect_equal(
    unname(coef(fits$`SA-QN`)),
    unname(coef(fits$QN)),
    tolerance = 1e-4
  )
  expect_identical(
    get_lavaanpl_internal(
      pmlcfa(
        lsat_model,
        LSAT,
        std.lv = TRUE,
        control = lavaanpl_control("SA", average_iterations = 50)
      ),
      "control"
    )$average_iterations,
    50L
  )
  expect_identical(
    get_lavaanpl_internal(
      pmlcfa(
        lsat_model,
        LSAT,
        std.lv = TRUE,
        control = lavaanpl_control("SA")
      ),
      "method"
    ),
    "SA"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, optim.method = "QN"),
    "lavaanpl_control"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, optim_method = "QN"),
    "lavaanpl_control"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, control = NULL),
    "must be created"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, control = list()),
    "must be created"
  )
})

#### lavaan's slots come from the engine, not from a second lavaan fit ####
local({
  set.seed(2)
  frame <- as.data.frame(bfi)[1:600, ]
  frame$x1 <- rnorm(600)
  frame$w <- runif(600, .5, 2)
  syntax <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nC ~ x1"
  fit <- pmlsem(syntax, frame, std.lv = TRUE, sampling.weights = "w")
  engine_fit <- get_lavaanpl_internal(fit)
  logl <- lavaan.pl:::with_rcpp_threads(
    engine_fit$cores,
    lavaan.pl:::eval_pl(engine_fit$parameter_vector, engine_fit)
  )$pl
  expect_identical(as.numeric(lavaan::lavInspect(fit, "loglik")), logl)
  expect_equal(fit@optim$fx, -logl / nobs(fit), tolerance = 1e-10)
  expect_identical(fit@Fit@fx, fit@optim$fx)
  expect_true(max(abs(colSums(lavScores(fit)))) / nobs(fit) < 1e-4)
  expect_identical(fit@Fit@converged, fit@optim$converged)
  expect_identical(fit@loglik$loglik, fit@optim$logl)
  expect_equal(length(fit@optim$dx), fit@optim$npar)
  expect_equal(
    fit@optim$dx,
    as.numeric(lavaan::lavInspect(fit, "gradient")) / nobs(fit)
  )
  if (at_home()) {
    expect_identical(fit@optim$logl, logl)
    refit <- lavaan::lavaan(
      slotOptions = fit@Options,
      slotParTable = fit@ParTable,
      slotSampleStats = fit@SampleStats,
      slotData = fit@Data
    )
    expect_true(lavaan::lavInspect(refit, "converged"))
  }
  expect_equal(
    as.numeric(fitMeasures(fit, "fmin")),
    -logl / nobs(fit),
    tolerance = 1e-10
  )
  fit_none <- pmlsem(
    syntax,
    frame,
    std.lv = TRUE,
    sampling.weights = "w",
    test = "none"
  )
  expect_equal(
    as.numeric(fitMeasures(fit_none, "fmin")),
    -as.numeric(logLik(fit_none)) / nobs(fit_none),
    tolerance = 1e-10
  )
  expect_equal(unname(vcov(fit)[1, 1]), parameterEstimates(fit)$se[1]^2)
  expect_false(isTRUE(all.equal(
    lavaan::lavInspect(fit, "start")$lambda,
    lavaan::lavInspect(fit, "est")$lambda,
    check.attributes = FALSE
  )))
  fit_ordinal <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)
  expect_equal(
    as.numeric(fitMeasures(fit_ordinal, "npar")),
    length(coef(fit_ordinal))
  )
  expect_true(all(is.finite(
    parameterEstimates(pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "none"))$est
  )))
  expect_warning(
    suppressMessages(pmlcfa(
      "A =~ A1 + A2\nC =~ C1 + C2 + C3",
      frame,
      std.lv = TRUE,
      se = "none"
    )),
    "ov variances are negative"
  )
})

#### lavaan's snake_case options and wrapper guards ####
local({
  fit <- pmlcfa(
    lsat_model,
    LSAT,
    std_lv = TRUE,
    control = lavaanpl_control("QN")
  )
  opts <- lavaan::lavInspect(fit, "options")
  expect_true(opts$std.lv)
  expect_identical(get_lavaanpl_internal(fit, "method"), "QN")
  expect_identical(opts$optim.method, "nlminb")
  expect_false(opts$ceq.simple)
  expect_error(
    pmlcfa(
      "eta =~ y1 + a*y2 + a*y3 + y4 + y5",
      LSAT,
      std.lv = TRUE,
      ceq.simple = TRUE
    ),
    "ceq.simple"
  )
  # Duplicate dot/snake spellings are rejected
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, std_lv = FALSE, se = "none"),
    "only once"
  )
  expect_error(
    pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      se = "none",
      check.post = TRUE,
      check_post = FALSE
    ),
    "Duplicate argument spelling"
  )
  # Wrappers reject explicit model.type
  expect_error(
    pmlcfa(lsat_model, LSAT, model.type = "sem"),
    "sets `model.type` itself"
  )
  expect_error(
    pmlsem(lsat_model, LSAT, model.type = "cfa"),
    "sets `model.type` itself"
  )
  expect_error(
    pmlgrowth(lsat_model, LSAT, model.type = "cfa"),
    "sets `model.type` itself"
  )
})

#### samplestats = FALSE gives the same fit ####
local({
  for (group in list(NULL, "gender")) {
    full <- pmlcfa(three_factors, bfi_sample, std.lv = TRUE, group = group)
    fast <- pmlcfa(
      three_factors,
      bfi_sample,
      std.lv = TRUE,
      group = group,
      samplestats = FALSE
    )
    expect_equal(coef(fast), coef(full))
    expect_equal(vcov(fast), vcov(full))
    expect_equal(logLik(fast), logLik(full))
    ll <- lavaan::lavInspect(full, "loglik")
    expect_equal(length(ll), lavaan::lavInspect(full, "ngroups"))
    expect_equal(sum(ll), as.numeric(logLik(full)))
  }
})

#### samplestats = FALSE also works with marker identification ####
local({
  full <- pmlcfa(lsat_model, LSAT)
  fast <- pmlcfa(lsat_model, LSAT, samplestats = FALSE)
  expect_equal(coef(fast), coef(full))
  expect_equal(vcov(fast), vcov(full))
})

#### information.meat and h1.information other than those used are refused ####
local({
  for (bad in list(
    list(information.meat = "hessian"),
    list(h1.information = "unstructured")
  )) {
    err <- tryCatch(
      do.call(
        pmlcfa,
        c(list(lsat_model, LSAT, std.lv = TRUE, test = "none"), bad)
      ),
      error = function(e) e
    )
    expect_inherits(err, "lavaanpl_unsupported")
  }
  fit <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    information.meat = "first.order",
    h1.information = "structured"
  )
  expect_true(lavaan::lavInspect(fit, "converged"))
})

#### Manifest-only (q == 0) models and unnamed estimator.args validation ####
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
  expect_true(lavaan::lavInspect(fit_delta, "converged"))
  expect_true(lavaan::lavInspect(fit_theta, "converged"))
  expect_equal(
    coef(fit_delta)[["y1~~y2"]],
    coef(fit_theta)[["y1~~y2"]],
    tolerance = 1e-4
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, estimator.args = list(1)),
    "must be named"
  )
})

#### silent = TRUE suppresses warnings/messages and records warnings ####
local({
  # Non-convergent QN fit triggers a convergence warning
  expect_warning(
    fit_loud <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      se = "none",
      control = lavaanpl_control("QN", maxeval = 1)
    ),
    "ucminf stopped"
  )
  expect_true(length(get_lavaanpl_internal(fit_loud, "warnings")) >= 1L)
  expect_true(any(grepl(
    "ucminf stopped",
    get_lavaanpl_internal(fit_loud, "warnings")
  )))

  # silent = TRUE suppresses both warnings and messages, yet still records warnings
  lsat_na <- LSAT
  lsat_na[1L, 1L] <- NA
  seen_warn <- FALSE
  seen_msg <- FALSE
  fit_quiet <- withCallingHandlers(
    pmlcfa(
      lsat_model,
      lsat_na,
      std.lv = TRUE,
      se = "none",
      control = lavaanpl_control("QN", maxeval = 1),
      silent = TRUE
    ),
    warning = function(w) {
      seen_warn <<- TRUE
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      seen_msg <<- TRUE
      invokeRestart("muffleMessage")
    }
  )
  expect_false(seen_warn)
  expect_false(seen_msg)
  expect_true(any(grepl(
    "ucminf stopped",
    get_lavaanpl_internal(fit_quiet, "warnings")
  )))

  # Clean fit records an empty character vector of warnings
  fit_clean <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "none")
  expect_identical(get_lavaanpl_internal(fit_clean, "warnings"), character())

  # verbose = TRUE and silent = TRUE conflict, and non-flag values are rejected
  err_class <- function(expr) {
    tryCatch(expr, error = function(e) class(e))
  }
  expect_true(
    "lavaanpl_args" %in%
      err_class(pmlcfa(
        lsat_model,
        LSAT,
        std.lv = TRUE,
        verbose = TRUE,
        silent = TRUE
      ))
  )
  expect_true(
    "lavaanpl_args" %in%
      err_class(pmlcfa(lsat_model, LSAT, std.lv = TRUE, silent = NA))
  )
  expect_true(
    "lavaanpl_invalid_control" %in%
      err_class(pmlcfa(lsat_model, LSAT, std.lv = TRUE, control = list()))
  )
  expect_true(
    "lavaanpl_unsupported" %in%
      err_class(pmlcfa(lsat_model, LSAT, std.lv = TRUE, estimator = "DWLS"))
  )
  fit_nostats <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    samplestats = FALSE
  )
  expect_true(
    "lavaanpl_unsupported" %in%
      err_class(lavaan::residuals(fit_nostats))
  )
  expect_true(
    "lavaanpl_args" %in%
      err_class(get_lavaanpl_internal(list()))
  )
})

#### Clustered models default to robust.cluster SE and clustered PLRT ####
local({
  lsat_cl <- cbind(LSAT, cl = rep(1:50, each = 20))
  fit_cl <- pmlcfa(lsat_model, lsat_cl, std.lv = TRUE, cluster = "cl")
  expect_true(lavaan::lavInspect(fit_cl, "converged"))
  expect_identical(lavaan::lavInspect(fit_cl, "options")$se, "robust.cluster")
  expect_true(
    "mean.var.adjusted" %in% names(lavaan::lavInspect(fit_cl, "test"))
  )

  # Explicit se = "robust.cluster" and test = "mean.var.adjusted" both work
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

  # se = "robust.cluster" without cluster is an error
  err <- tryCatch(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "robust.cluster"),
    error = function(e) e
  )
  expect_inherits(err, "lavaanpl_args")

  # Multilevel syntax with cluster still triggers lavaanpl_unsupported
  ml_err <- tryCatch(
    pmlcfa(
      "level: 1\nf1 =~ y1 + y2 + y3 + y4 + y5\nlevel: 2\nf2 =~ y1 + y2 + y3 + y4 + y5",
      lsat_cl,
      cluster = "cl"
    ),
    error = function(e) e
  )
  expect_inherits(ml_err, "lavaanpl_unsupported")
  expect_true(grepl("Multilevel", conditionMessage(ml_err)))

  efa_err <- tryCatch(
    pmlcfa(
      "efa('b')*f1 + efa('b')*f2 =~ y1 + y2 + y3 + y4 + y5",
      LSAT,
      std.lv = TRUE
    ),
    error = function(e) e
  )
  expect_inherits(efa_err, "lavaanpl_unsupported")
  expect_true(grepl("efa()", conditionMessage(efa_err), fixed = TRUE))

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

#### do.fit = FALSE returns an unfitted lavaan.pl object ####
local({
  unfit <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, do.fit = FALSE)
  expect_inherits(unfit, "lavaan.pl")
  expect_false(lavaan::lavInspect(unfit, "options")$do.fit)
  expect_false(lavaan::lavInspect(unfit, "converged"))
  expect_equal(length(coef(unfit)), 10L)
  expect_true(is.data.frame(lavaan::parTable(unfit)))
  expect_true(is.list(lavaan::lavInspect(unfit, "free")))
  expect_true(any(grepl(
    "lavaan.pl",
    capture.output(show(unfit)),
    fixed = TRUE
  )))
  expect_true(length(capture.output(summary(unfit))) > 0L)
  expect_true(any(grepl(
    "do.fit = FALSE",
    capture.output(print(get_lavaanpl_internal(unfit))),
    fixed = TRUE
  )))

  # Unsupported features are still validated when do.fit = FALSE
  expect_error(
    pmlcfa(
      "A =~ A1 + a*A2 + A3\nC =~ C1 + C2 + C3\na > 2",
      bfi,
      std.lv = TRUE,
      do.fit = FALSE
    ),
    "Inequality constraints"
  )

  # Non-logical do.fit is rejected
  expect_true(
    "lavaanpl_args" %in%
      tryCatch(
        pmlcfa(lsat_model, LSAT, std.lv = TRUE, do.fit = NA),
        error = function(e) class(e)
      )
  )

  # Post-fit helpers raise lavaanpl_not_fitted on unfitted objects
  for (expr in list(
    quote(logLik(unfit)),
    quote(lavaanpl_diagnostics(unfit)),
    quote(plot(unfit)),
    quote(lavScores(unfit)),
    quote(bootstrapLavaan(unfit, R = 2))
  )) {
    err <- tryCatch(eval(expr), error = function(e) e)
    expect_inherits(err, "lavaanpl_not_fitted")
  }

  # update(unfit, do.fit = TRUE) fits the model
  fitted <- update(unfit, do.fit = TRUE, se = "none")
  expect_true(lavaan::lavInspect(fitted, "options")$do.fit)
  expect_true(lavaan::lavInspect(fitted, "converged"))

  # lavTestLRT also rejects unfitted models
  expect_inherits(
    tryCatch(lavTestLRT(fitted, unfit), error = function(e) e),
    "lavaanpl_not_fitted"
  )
})

#### se aliases, unsupported se values, and se = "bootstrap" ####
local({
  # se = "sandwich" maps silently to "robust.huber.white"
  fit_hw <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
  seen_msg <- FALSE
  fit_sw <- withCallingHandlers(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "sandwich", test = "none"),
    message = function(m) {
      seen_msg <<- TRUE
      invokeRestart("muffleMessage")
    }
  )
  expect_false(seen_msg)
  expect_identical(
    lavaan::lavInspect(fit_sw, "options")$se,
    "robust.huber.white"
  )
  expect_equal(vcov(fit_sw), vcov(fit_hw))

  # Unsupported se values (including "robust" under PML) raise lavaanpl_unsupported
  for (bad_se in c("robust", "robust.sem", "twostep")) {
    err <- tryCatch(
      pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = bad_se, test = "none"),
      error = function(e) e
    )
    expect_inherits(err, "lavaanpl_unsupported")
  }

  # se = "bootstrap" runs bootstrap draws and populates @boot and @vcov
  fit_boot <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "bootstrap",
    bootstrap = 4L,
    iseed = 42L,
    test = "none"
  )
  expect_identical(lavaan::lavInspect(fit_boot, "options")$se, "bootstrap")
  boot_draws <- lavaan::lavInspect(fit_boot, "boot")
  expect_equal(dim(boot_draws), c(4L, 10L))
  expect_equal(
    unclass(unname(vcov(fit_boot))),
    unname(stats::cov(boot_draws) * 3 / 4),
    tolerance = 1e-12
  )
  expect_true(any(grepl(
    "Bootstrap",
    capture.output(summary(fit_boot)),
    fixed = TRUE
  )))
  pe_boot <- suppressWarnings(parameterEstimates(
    fit_boot,
    boot.ci.type = "perc"
  ))
  expect_true(all(c("ci.lower", "ci.upper") %in% names(pe_boot)))

  # Reproducible with iseed
  fit_boot2 <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "bootstrap",
    bootstrap = 4L,
    iseed = 42L,
    test = "none"
  )
  expect_equal(vcov(fit_boot2), vcov(fit_boot))
})

#### Upfront validation for data / sample.cov and unsupported missing options ####
local({
  S <- diag(5)
  dimnames(S) <- list(paste0("y", 1:5), paste0("y", 1:5))
  err_cov <- tryCatch(
    pmlcfa(
      lsat_model,
      sample.cov = S,
      sample.nobs = 100L,
      ordered = FALSE,
      std.lv = TRUE
    ),
    error = function(e) e
  )
  expect_inherits(err_cov, "lavaanpl_unsupported")
  expect_true(grepl("sample.cov", conditionMessage(err_cov), fixed = TRUE))

  err_null <- tryCatch(
    pmlcfa(lsat_model, data = NULL, std.lv = TRUE),
    error = function(e) e
  )
  expect_inherits(err_null, "lavaanpl_unsupported")

  err_type <- tryCatch(
    pmlcfa(lsat_model, data = 1:5, std.lv = TRUE),
    error = function(e) e
  )
  expect_inherits(err_type, "lavaanpl_invalid_data")

  for (bad_miss in c("doubly.robust", "fiml", "ml")) {
    err_m <- tryCatch(
      pmlcfa(lsat_model, LSAT, std.lv = TRUE, missing = bad_miss),
      error = function(e) e
    )
    expect_inherits(err_m, "lavaanpl_unsupported")
    expect_true(grepl(bad_miss, conditionMessage(err_m), fixed = TRUE))
  }
})

#### bootstrapLavaan() works out of scope and preserves test/se for custom FUN ####
local({
  # Data and model objects removed from caller scope still bootstrap cleanly
  make_fit <- function() {
    tmp_data <- LSAT[1:400, ]
    tmp_mod <- "eta =~ y1 + y2 + y3 + y4 + y5"
    pmlcfa(tmp_mod, tmp_data, std.lv = TRUE, se = "none", test = "none")
  }
  fit_scoped <- make_fit()
  boot_out <- bootstrapLavaan(fit_scoped, R = 2L, iseed = 11L)
  expect_equal(dim(boot_out), c(2L, 10L))

  # Multigroup fit out of scope also reconstructs group column cleanly
  make_mg_fit <- function() {
    d_mg <- cbind(LSAT, g = rep(c("a", "b"), length.out = nrow(LSAT)))
    pmlcfa(
      lsat_model,
      d_mg,
      group = "g",
      std.lv = TRUE,
      se = "none",
      test = "none"
    )
  }
  boot_mg <- bootstrapLavaan(make_mg_fit(), R = 2L, iseed = 12L)
  expect_equal(nrow(boot_mg), 2L)

  # FUN = "fitMeasures" preserves test statistics instead of returning NAs
  fit_test <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)
  boot_fm <- bootstrapLavaan(
    fit_test,
    R = 2L,
    FUN = "fitMeasures",
    fit.measures = c("chisq.scaled", "pl_aic"),
    iseed = 13L
  )
  expect_equal(dim(boot_fm), c(2L, 2L))
  expect_true(all(is.finite(boot_fm[, "chisq.scaled"])))
  expect_true(all(is.finite(boot_fm[, "pl_aic"])))
})

#### lavInspect() / inspect() C++ gradient and constrained information ####
local({
  # Gradient from C++ matches lavaan's PML gradient (even with samplestats = FALSE)
  fit_step <- suppressWarnings(pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    control = lavaanpl_control("QN", maxeval = 1L),
    se = "none",
    test = "none"
  ))
  g_pl <- lavaan::lavInspect(fit_step, "gradient")
  g_lav <- lavaan::lavInspect(as(fit_step, "lavaan"), "gradient")
  expect_equal(as.numeric(g_pl), as.numeric(g_lav), tolerance = 1e-6)
  expect_identical(names(g_pl), names(coef(fit_step)))
  expect_equal(
    as.numeric(lavaan::inspect(fit_step, "gradient")),
    as.numeric(g_pl),
    tolerance = 1e-12
  )

  # Constrained observed info, first-order info, and Hessian match lavaan
  # and work without sample statistics
  fit_con <- pmlcfa(
    "eta =~ a*y1 + a*y2 + y3 + y4 + y5",
    LSAT,
    std.lv = TRUE,
    test = "none"
  )
  fit_con_ns <- pmlcfa(
    "eta =~ a*y1 + a*y2 + y3 + y4 + y5",
    LSAT,
    std.lv = TRUE,
    samplestats = FALSE,
    test = "none"
  )
  for (key in c("information.observed", "first.order", "hessian")) {
    m_pl <- lavaan::lavInspect(fit_con, key)
    m_ns <- lavaan::lavInspect(fit_con_ns, key)
    m_lav <- lavaan::lavInspect(as(fit_con, "lavaan"), key)
    expect_equal(unclass(m_pl), unclass(m_lav), tolerance = 1e-5)
    expect_equal(unclass(m_ns), unclass(m_pl), tolerance = 1e-10)
    expect_equal(
      unclass(lavaan::inspect(fit_con, key)),
      unclass(m_pl),
      tolerance = 1e-12
    )
  }
  h_tech <- lavaan::lavTech(fit_con, "hessian", add_labels = TRUE)
  expect_identical(rownames(h_tech), names(coef(fit_con)))
  expect_identical(class(h_tech), c("matrix", "array"))
  g_plain <- lavaan::lavInspect(fit_step, "gradient", add_class = FALSE)
  expect_identical(class(g_plain), "numeric")
  expect_identical(names(g_plain), names(coef(fit_step)))
  expect_identical(
    colnames(lavaan::lavTech(fit_con, "est", add_labels = TRUE)$lambda),
    "eta"
  )
})

#### effect.coding = TRUE converges under the default QN ####
local({
  # Ordinal data (LSAT)
  fit_ec_ord <- pmlcfa(lsat_model, LSAT, effect.coding = TRUE)
  expect_true(lavaan::lavInspect(fit_ec_ord, "converged"))
  lam_ord <- lavaan::lavInspect(fit_ec_ord, "est")$lambda
  expect_equal(sum(lam_ord), nrow(lam_ord), tolerance = 1e-5)

  # Numeric data (HolzingerSwineford1939)
  hs_model <- "visual =~ x1 + x2 + x3\ntextual =~ x4 + x5 + x6\nspeed =~ x7 + x8 + x9"
  fit_ec_num <- pmlcfa(
    hs_model,
    lavaan::HolzingerSwineford1939,
    ordered = FALSE,
    effect.coding = TRUE
  )
  expect_true(lavaan::lavInspect(fit_ec_num, "converged"))
  lam_num <- lavaan::lavInspect(fit_ec_num, "est")$lambda
  expect_equal(unname(colSums(lam_num)), rep(3, 3), tolerance = 1e-5)
})

#### Free lavaan parameters without an engine counterpart are refused ####
local({
  set.seed(1)
  latent <- lavaan::simulateData(
    "f1 =~ .8*y1 + .7*y2 + .6*y3 + .7*y4\n y9 ~ .3*f1 + .2*x1\n y8 ~ .3*x1",
    sample.nobs = 400
  )
  items <- c(paste0("y", 1:4), "y8", "y9")
  for (v in items)
    latent[[v]] <- cut(latent[[v]], c(-Inf, -.5, .4, Inf), labels = FALSE)
  err <- tryCatch(
    pmlsem(
      "f1 =~ y1 + y2 + y3 + y4\n y9 ~ f1\n f1 ~~ y9\n y8 ~ x1",
      data = latent,
      ordered = items,
      do.fit = FALSE
    ),
    error = function(e) e
  )
  expect_inherits(err, "lavaanpl_unsupported")
  expect_true(grepl("y9 ~~ y8", conditionMessage(err), fixed = TRUE))
})

local({
  fit_pl <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)
  fit_lav <- lavaan::cfa(
    "visual =~ x1 + x2 + x3",
    lavaan::HolzingerSwineford1939
  )
  expect_equal(
    unclass(lavScores(fit_lav)),
    unclass(lavaan::lavScores(fit_lav))
  )
  expect_inherits(
    tryCatch(lavScores(fit_pl, scaling = TRUE), error = function(e) e),
    "lavaanpl_unsupported"
  )
  expect_identical(
    lavScores(fit_pl, ignore_constraints = TRUE),
    lavScores(fit_pl)
  )
  bt <- bootstrapLavaan(
    fit_pl,
    r = 2L,
    fun = "coef",
    keep_idx = TRUE,
    iseed = 1L
  )
  expect_equal(nrow(bt), 2L)
  expect_false(is.null(attr(bt, "boot.idx")))
  expect_inherits(
    tryCatch(bootstrapLavaan(fit_pl, R = 2L, r = 2L), error = function(e) e),
    "lavaanpl_args"
  )
  expect_identical(lavaanpl_control("SA", seed = 0)$seed, 0L)
  expect_identical(lavaanpl_control("SA-QN", seed = 0)$seed, 0L)
  prev_threads <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = NA)
  on.exit(
    if (is.na(prev_threads)) {
      Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS")
    } else {
      Sys.setenv(RCPP_PARALLEL_NUM_THREADS = prev_threads)
    },
    add = TRUE
  )
  Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS")
  lavaan.pl:::with_rcpp_threads(1L, NULL)
  expect_identical(Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = ""), "")

  fit_inf <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    information = c("observed", "observed"),
    do.fit = FALSE
  )
  expect_inherits(fit_inf, "lavaan.pl")
  expect_inherits(
    tryCatch(
      pmlcfa(
        lsat_model,
        LSAT,
        std.lv = TRUE,
        information = c("observed", "expected")
      ),
      error = function(e) e
    ),
    "lavaanpl_unsupported"
  )
  fit_ustart <- pmlcfa(
    "eta =~ start(0.9)*y1 + y2 + y3 + y4 + y5",
    LSAT,
    std.lv = TRUE
  )
  expect_false(identical(
    get_lavaanpl_internal(fit_ustart, "init"),
    get_lavaanpl_internal(fit_pl, "init")
  ))
  expect_inherits(
    tryCatch(
      lavInspect(fit_pl, "information.expected"),
      error = function(e) e
    ),
    "lavaanpl_unsupported"
  )
})

#### lavScores(), lavInspect(), and fitMeasures() work natively and match lavaan ####
local({
  mod <- "f =~ y1 + y2 + y3 + y4 + y5"
  fit_pl <- pmlcfa(mod, LSAT, std.lv = TRUE, control = lavaanpl_control("QN"))
  fit_lav <- lavaan::cfa(
    mod,
    LSAT,
    ordered = TRUE,
    std.lv = TRUE,
    estimator = "PML"
  )

  sc_pl <- lavScores(fit_pl)
  sc_lav <- lavaan::lavScores(fit_lav)
  expect_equal(dim(sc_pl), dim(sc_lav))
  expect_equal(unname(sc_pl), unname(sc_lav), tolerance = 1e-4)

  expect_equal(
    as.numeric(lavaan::lavInspect(fit_pl, "loglik")),
    as.numeric(logLik(fit_pl))
  )
  info_pl <- unclass(lavaan::lavInspect(fit_pl, "information.observed"))
  info_lav <- unclass(lavaan::lavInspect(fit_lav, "information.observed"))
  expect_equal(info_pl, info_lav, tolerance = 1e-4)

  fo_pl <- unclass(lavaan::lavInspect(fit_pl, "first.order"))
  fo_lav <- unclass(lavaan::lavInspect(fit_lav, "first.order"))
  expect_equal(fo_pl, fo_lav, tolerance = 1e-4)

  inv_pl <- unclass(lavaan::lavInspect(fit_pl, "inverted.information"))
  inv_lav <- unclass(lavaan::lavInspect(fit_lav, "inverted.information"))
  expect_equal(inv_pl, inv_lav, tolerance = 1e-4)

  fm <- fitMeasures(fit_pl, c("logl", "efp", "pl_aic", "pl_bic"))
  expect_equal(unname(fm["logl"]), as.numeric(logLik(fit_pl)))
  expect_equal(unname(fm["pl_aic"]), stats::AIC(fit_pl))
  expect_equal(unname(fm["pl_bic"]), stats::BIC(fit_pl))
})

#### lavScores() matches lavaan: groups, equality, empty cases ####
local({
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
  fit_pl <- do.call(pmlcfa, args)
  fit_lav <- do.call(
    lavaan::cfa,
    c(args, ordered = TRUE, estimator = "PML")
  )
  expect_equal(
    unname(lavScores(fit_pl)),
    unname(lavaan::lavScores(fit_lav, remove_empty_cases = FALSE)[-c(5, 9), ]),
    tolerance = 1e-4
  )
  full <- list(
    remove_duplicated = FALSE,
    ignore_constraints = TRUE,
    remove_empty_cases = FALSE
  )
  expect_equal(
    do.call(lavScores, c(list(fit_pl), full)),
    do.call(lavaan::lavScores, c(list(fit_lav), full)),
    tolerance = 1e-4
  )
  expect_inherits(
    tryCatch(
      lavScores(fit_pl, remove_duplicated = FALSE),
      error = function(e) e
    ),
    "lavaanpl_unsupported"
  )
})

#### fitMeasures() and lavTestLRT() work with test = "none" ####
local({
  f0 <- pmlcfa("f =~ y1 + y2 + y3 + y4 + y5", LSAT, test = "none")
  f1 <- pmlcfa("f =~ a*y1 + a*y2 + y3 + y4 + y5", LSAT, test = "none")
  lrt <- lavTestLRT(f0, f1)
  expect_true(is.data.frame(lrt))
  expect_true(is.finite(lrt[["Chisq diff"]][2]))
  expect_true(is.finite(lrt[["Pr(>Chisq)"]][2]))

  fm_sub <- fitMeasures(f0, c("logl", "efp", "pl_aic", "pl_bic"))
  expect_true(all(is.finite(fm_sub)))
  fm_all <- fitMeasures(f0)
  expect_true(all(c("logl", "efp", "pl_aic", "pl_bic") %in% names(fm_all)))
})

#### se = "standard", se = "first.order", summary(), update(), and bootstrapLavaan() ####
local({
  mod <- "f =~ y1 + y2 + y3 + y4 + y5"
  f_rob <- pmlcfa(mod, LSAT, std.lv = TRUE, test = "none")
  f_std <- pmlcfa(mod, LSAT, std.lv = TRUE, se = "standard", test = "none")
  f_fo <- pmlcfa(mod, LSAT, std.lv = TRUE, se = "first.order", test = "none")
  expect_true(all(is.finite(parameterEstimates(f_std)$se)))
  expect_true(all(is.finite(parameterEstimates(f_fo)$se)))
  expect_false(isTRUE(all.equal(
    parameterEstimates(f_rob)$se,
    parameterEstimates(f_std)$se
  )))
  expect_false(isTRUE(all.equal(
    parameterEstimates(f_rob)$se,
    parameterEstimates(f_fo)$se
  )))

  s <- summary(f_rob)
  expect_inherits(s, "lavaan.pl.summary")
  expect_stdout(print(s), "lavaan.pl")

  call_only <- update(f_rob, std.lv = FALSE, evaluate = FALSE)
  expect_true(is.call(call_only))
  f_upd <- update(f_rob, "f =~ a*y1 + a*y2 + y3 + y4 + y5")
  expect_equal(unname(coef(f_upd)["f=~y1"]), unname(coef(f_upd)["f=~y2"]))
  expect_equal(
    get_lavaanpl_internal(f_upd, "dims")$npar,
    get_lavaanpl_internal(f_rob, "dims")$npar - 1L
  )

  bt <- bootstrapLavaan(f_rob, R = 3, FUN = coef, iseed = 42, keep.idx = TRUE)
  expect_equal(nrow(bt), 3L)
  expect_equal(ncol(bt), length(coef(f_rob)))
  expect_true(all(is.finite(bt)))
  expect_equal(dim(attr(bt, "boot.idx")), c(3L, nrow(LSAT)))
  bt_repeat <- bootstrapLavaan(f_rob, R = 3, FUN = coef, iseed = 42)
  expect_equal(as.numeric(bt), as.numeric(bt_repeat))
  if (at_home() && requireNamespace("mizu", quietly = TRUE)) {
    bt_mizu <- tryCatch(
      bootstrapLavaan(
        f_rob,
        R = 3,
        FUN = coef,
        parallel = "mizu",
        ncpus = 2L,
        iseed = 42
      ),
      error = function(e) NULL
    )
    if (!is.null(bt_mizu))
      expect_equal(as.numeric(bt_mizu), as.numeric(bt), tolerance = 1e-6)
  }
})

#### Matrix data input and clean S4 namespace method tables ####
local({
  fit_mat <- pmlcfa(
    "f =~ y1 + y2 + y3 + y4 + y5",
    as.matrix(LSAT),
    test = "none"
  )
  expect_inherits(fit_mat, "lavaan.pl")
  expect_true(lavaan::lavInspect(fit_mat, "converged"))

  ns <- asNamespace("lavaan.pl")
  tbl_names <- ls(ns, pattern = "^\\.__T__", all.names = TRUE)
  for (tn in tbl_names) {
    sigs <- ls(get(tn, envir = ns), all.names = TRUE)
    expect_identical(sigs, "lavaan.pl", info = tn)
  }
})

#### lavInspect() and lavTech() are re-exported from lavaan ####
local({
  expect_identical(lavaan.pl::lavInspect, lavaan::lavInspect)
  expect_identical(lavaan.pl::lavTech, lavaan::lavTech)
})
