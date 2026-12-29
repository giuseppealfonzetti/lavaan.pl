source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

eight_items <- c("A1", "A2", "A3", "A4", "C1", "C2", "C3", "C4")
bfi_400 <- bfi_sample(eight_items, 400)
two_factors <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3"

#### Control constructors return classed lists with defaults ####
local({
  ucminf_control <- lavaanpl_control("QN")
  sa_control <- lavaanpl_control("SA")
  saqn_control <- lavaanpl_control("SA-QN")
  expect_inherits(ucminf_control, "lavaanpl_qn_control")
  expect_inherits(sa_control, "lavaanpl_sa_control")
  expect_inherits(saqn_control, "lavaanpl_sa_control")
  expect_equal(
    unclass(ucminf_control),
    list(grtol = 1e-6, xtol = 1e-12, stepmax = 1, maxeval = 500L)
  )
  expect_equal(
    unclass(sa_control),
    list(
      pairs_per_iteration = 16L,
      alpha = 0.2,
      burn_iterations = NULL,
      average_iterations = NULL,
      tol = 0.75,
      sqn_memory = 10L,
      decay = 0.51,
      seed = 123L,
      burn_units = 8L,
      max_average_units = 352L,
      max_burn_step = 1
    )
  )
  expect_equal(
    unclass(saqn_control),
    list(
      pairs_per_iteration = 16L,
      alpha = 0.2,
      burn_iterations = NULL,
      sqn_memory = 10L,
      seed = 123L,
      burn_units = NULL,
      max_burn_step = 1,
      fisher_damping = 1e-4,
      full_fisher = TRUE,
      grtol = 1e-6,
      xtol = 1e-12,
      stepmax = 1,
      maxeval = 500L,
      nstarts = 1L
    )
  )
  sa_custom <- lavaanpl_control(
    "SA",
    seed = 0,
    burn_iterations = 60,
    average_iterations = 80,
    burn_units = 12,
    max_average_units = 500,
    max_burn_step = 0.5
  )
  expect_identical(sa_custom$seed, 0L)
  expect_identical(sa_custom$burn_iterations, 60L)
  expect_identical(sa_custom$average_iterations, 80L)
  expect_identical(sa_custom$burn_units, 12L)
  expect_identical(sa_custom$max_average_units, 500L)
  expect_identical(sa_custom$max_burn_step, 0.5)
  saqn_custom <- lavaanpl_control(
    "SA-QN",
    seed = 0,
    nstarts = 2,
    sqn_memory = 5,
    full_fisher = FALSE,
    burn_units = 10,
    max_burn_step = 0.25
  )
  expect_identical(saqn_custom$seed, 0L)
  expect_identical(saqn_custom$nstarts, 2L)
  expect_identical(saqn_custom$sqn_memory, 5L)
  expect_false(saqn_custom$full_fisher)
  expect_identical(saqn_custom$burn_units, 10L)
  expect_identical(saqn_custom$max_burn_step, 0.25)
})

#### Control constructors validate their arguments ####
local({
  bad_controls <- list(
    quote(lavaanpl_control("QN", maxeval = 0)),
    quote(lavaanpl_control("QN", grtol = -1)),
    quote(lavaanpl_control("QN", maxeval = 10.5)),
    quote(lavaanpl_control("QN", maxeval = 1e10)),
    quote(lavaanpl_control(maxeval = 0)),
    quote(lavaanpl_control("SA-QN", fisher_damping = 0)),
    quote(lavaanpl_control("SA-QN", sqn_memory = -1)),
    quote(lavaanpl_control("SA-QN", alpha = 0)),
    quote(lavaanpl_control("SA-QN", nstarts = 0)),
    quote(lavaanpl_control("SA-QN", full_fisher = NA)),
    quote(lavaanpl_control("SA-QN", burn_units = 0)),
    quote(lavaanpl_control("SA-QN", max_burn_step = 0)),
    quote(lavaanpl_control("SA", pairs_per_iteration = 0)),
    quote(lavaanpl_control("SA", burn_iterations = 0)),
    quote(lavaanpl_control("SA", burn_units = 0)),
    quote(lavaanpl_control("SA", burn_units = NULL)),
    quote(lavaanpl_control("SA", burn_units = 2.5)),
    quote(lavaanpl_control("SA", average_iterations = 0)),
    quote(lavaanpl_control("SA", max_average_units = 0)),
    quote(lavaanpl_control("SA", max_average_units = NULL)),
    quote(lavaanpl_control("SA", max_burn_step = 0)),
    quote(lavaanpl_control("SA", max_burn_step = -1)),
    quote(lavaanpl_control("SA", max_burn_step = Inf)),
    quote(lavaanpl_control("SA", max_burn_step = NA)),
    quote(lavaanpl_control("SA", tol = 0)),
    quote(lavaanpl_control("SA", tol = NA)),
    quote(lavaanpl_control("SA", tol = Inf)),
    quote(lavaanpl_control("SA", alpha = 1)),
    quote(lavaanpl_control("SA", alpha = NA)),
    quote(lavaanpl_control("SA", seed = -1)),
    quote(lavaanpl_control("SA", decay = 0.5)),
    quote(lavaanpl_control("SA", decay = 1.0))
  )
  for (expr in bad_controls) {
    expect_error(
      eval(expr),
      class = "lavaanpl_invalid_control",
      info = deparse1(expr)
    )
  }
  expect_error(lavaanpl_control("nope"))
  for (expr in list(
    quote(lavaanpl_control("SA", fisher_damping = 1e-4)),
    quote(lavaanpl_control("SA-QN", tol = 1)),
    quote(lavaanpl_control("SA-QN", average_iterations = 10)),
    quote(lavaanpl_control("SA-QN", max_average_units = 100)),
    quote(lavaanpl_control("SA", gain = "hessian")),
    quote(lavaanpl_control("QN", average_iterations = 5)),
    quote(lavaanpl_control("QN", burn_units = 4)),
    quote(lavaanpl_control("QN", max_burn_step = 1))
  )) {
    expect_error(eval(expr), "unused argument", info = deparse1(expr))
  }
})

#### Integer items are ordinal by default and continuous-looking items are rejected ####
local({
  integers <- as.data.frame(lapply(LSAT, function(x) as.integer(x) - 1L))
  expect_equal(
    coef(pmlcfa(lsat_model, integers, std.lv = TRUE, test = "none")),
    coef(pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none"))
  )
  continuous <- replace(integers, "y1", list(integers$y1 + 0.5))
  expect_error(
    pmlcfa(lsat_model, continuous, std.lv = TRUE),
    "non-integer values or more than 10 categories",
    class = "lavaanpl_invalid_data"
  )
  many <- replace(integers, "y1", list(rep(0:11, length.out = nrow(integers))))
  expect_error(
    pmlcfa(lsat_model, many, std.lv = TRUE),
    "y1 would be ordinal",
    class = "lavaanpl_invalid_data"
  )
  expect_inherits(
    pmlcfa(
      lsat_model,
      continuous[1:200, ],
      std.lv = TRUE,
      ordered = c("y2", "y3", "y4", "y5"),
      samplestats = FALSE,
      test = "none"
    ),
    "lavaan.pl"
  )
})

#### Estimators other than PML are left to lavaan ####
local({
  wrappers <- list(cfa = pmlcfa, sem = pmlsem, growth = pmlgrowth)
  for (nm in names(wrappers)) {
    expect_error(
      wrappers[[nm]](lsat_model, LSAT, estimator = "DWLS"),
      paste0("lavaan::", nm),
      class = "lavaanpl_unsupported",
      info = nm
    )
  }
  expect_inherits(
    get_lavaanpl_internal(pmlcfa(
      lsat_model,
      LSAT,
      estimator = "PML",
      se = "none",
      test = "none"
    )),
    "lavaanpl_internal"
  )
})

#### control, estimator.args, and optim.method validation ####
local({
  cases <- list(
    list(
      args = list(control = list(ctrl = list(maxeval = 5))),
      pat = "lavaanpl_control",
      cls = "lavaanpl_invalid_control"
    ),
    list(
      args = list(control = NULL),
      pat = "must be created",
      cls = "lavaanpl_invalid_control"
    ),
    list(
      args = list(control = list()),
      pat = "must be created",
      cls = "lavaanpl_invalid_control"
    ),
    list(
      args = list(optim.method = "QN"),
      pat = "lavaanpl_control",
      cls = "lavaanpl_invalid_control"
    ),
    list(
      args = list(optim_method = "QN"),
      pat = "lavaanpl_control",
      cls = "lavaanpl_invalid_control"
    ),
    list(
      args = list(estimator.args = list(method = "SA")),
      pat = "lavaanpl_control",
      cls = "lavaanpl_args"
    ),
    list(
      args = list(estimator.args = list(init = 1)),
      pat = "Unsupported.*estimator\\.args.*init",
      cls = "lavaanpl_args"
    ),
    list(
      args = list(estimator.args = list(1)),
      pat = "must be named",
      cls = "lavaanpl_args"
    )
  )
  for (case in cases) {
    expect_error(
      do.call(pmlcfa, c(list(lsat_model, LSAT, std.lv = TRUE), case$args)),
      case$pat,
      class = case$cls,
      info = names(case$args)
    )
  }
})

#### Data, sample.cov, empty ordinal categories, and missing option validation ####
local({
  S <- diag(5)
  dimnames(S) <- list(paste0("y", 1:5), paste0("y", 1:5))
  expect_error(
    pmlcfa(
      lsat_model,
      sample.cov = S,
      sample.nobs = 100L,
      ordered = FALSE,
      std.lv = TRUE
    ),
    "sample\\.cov",
    class = "lavaanpl_unsupported"
  )
  expect_error(
    pmlcfa(lsat_model, data = NULL, std.lv = TRUE),
    "Raw",
    class = "lavaanpl_unsupported"
  )
  expect_error(
    pmlcfa(lsat_model, data = 1:5, std.lv = TRUE),
    "data frame or matrix",
    class = "lavaanpl_invalid_data"
  )
  for (bad_miss in c("doubly.robust", "fiml", "ml")) {
    expect_error(
      pmlcfa(lsat_model, LSAT, std.lv = TRUE, missing = bad_miss),
      bad_miss,
      class = "lavaanpl_unsupported",
      info = bad_miss
    )
  }

  empty_mg <- cbind(
    bfi_400[, c("A1", "A2", "A3", "A4")],
    g = rep(c("g1", "g2"), each = 200)
  )
  empty_mg$A1[empty_mg$g == "g2" & empty_mg$A1 == "1"] <- "2"
  expect_error(
    pmlcfa(
      "A =~ A1 + A2 + A3 + A4",
      empty_mg,
      group = "g",
      std.lv = TRUE,
      samplestats = FALSE,
      do.fit = FALSE
    ),
    "Every category",
    class = "lavaanpl_invalid_data"
  )
})

#### Information, SE, and covariate option validation ####
local({
  fit_inf <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    information = c("observed", "observed"),
    do.fit = FALSE
  )
  expect_inherits(fit_inf, "lavaan.pl")
  expect_error(
    pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      information = c("observed", "expected")
    ),
    "observed",
    class = "lavaanpl_unsupported"
  )
  for (bad in list(
    list(information.meat = "hessian"),
    list(h1.information = "unstructured")
  )) {
    expect_error(
      do.call(
        pmlcfa,
        c(list(lsat_model, LSAT, std.lv = TRUE, do.fit = FALSE), bad)
      ),
      class = "lavaanpl_unsupported",
      info = names(bad)
    )
  }
  fit_ok <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    information.meat = "first.order",
    h1.information = "structured",
    do.fit = FALSE
  )
  expect_inherits(fit_ok, "lavaan.pl")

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
  expect_identical(lavInspect(fit_sw, "options")$se, "robust.huber.white")
  expect_equal(vcov(fit_sw), vcov(fit_hw))

  for (bad_se in c("robust", "robust.sem", "twostep")) {
    expect_error(
      pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = bad_se, test = "none"),
      class = "lavaanpl_unsupported",
      info = bad_se
    )
  }
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, se = "robust.cluster"),
    "cluster",
    class = "lavaanpl_args"
  )

  lsat_x <- cbind(LSAT, x1 = seq_len(nrow(LSAT)) / nrow(LSAT))
  expect_error(
    pmlsem(
      paste(lsat_model, "\neta ~ x1"),
      lsat_x,
      ordered = paste0("y", 1:5),
      conditional.x = FALSE,
      do.fit = FALSE
    ),
    "conditional\\.x",
    class = "lavaanpl_unsupported"
  )
})

#### Unsupported model features and constraints are rejected ####
local({
  bfi_weighted <- data.frame(bfi_400, w = 1)
  lsat_cl <- cbind(LSAT, cl = rep(1:50, each = 20))
  cases <- list(
    list(
      model = "A =~ A1 + a*A2 + A3\nC =~ C1 + C2 + C3\na > 2",
      pat = "Inequality constraints",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "A =~ A1 + a*A2 + b*A3\nC =~ C1 + C2 + C3\na > b",
      pat = "Inequality constraints",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = two_factors,
      args = list(bounds = "standard"),
      pat = "bounds",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = two_factors,
      data = bfi_weighted,
      args = list(
        sampling.weights = "w",
        sampling.weights.normalization = "none"
      ),
      pat = "normalization",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v*A\nA ~~ c*C\nc == v",
      std_lv = FALSE,
      pat = "covariances and variances",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v1*A\nC ~~ v2*C\nv1 == v2 + 0.5",
      std_lv = FALSE,
      pat = "variances",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v1*A\nC ~~ v2*C\nv1 == -1*v2",
      std_lv = FALSE,
      pat = "ratios",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ v1*A\nv1 == 0",
      std_lv = FALSE,
      pat = "must be positive",
      cls = "lavaanpl_invalid_model"
    ),
    list(
      model = "A =~ A1 + a*A2 + A3\nA1 | t*t1\na == t",
      pat = "must not involve other parameters",
      cls = "lavaanpl_invalid_model"
    ),
    list(
      model = "eta =~ a*y1 + b*y2 + y3 + y4 + y5\na == b^2",
      data = LSAT,
      pat = "Nonlinear equality constraints",
      cls = "lavaanpl_unsupported"
    ),
    list(
      fn = pmlsem,
      model = "comp <~ y1 + y2 + y3\neta =~ y4 + y5 + comp",
      data = LSAT,
      pat = "Composites",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "level: 1\nf1 =~ y1 + y2 + y3 + y4 + y5\nlevel: 2\nf2 =~ y1 + y2 + y3 + y4 + y5",
      data = lsat_cl,
      std_lv = FALSE,
      args = list(cluster = "cl"),
      pat = "Multilevel",
      cls = "lavaanpl_unsupported"
    ),
    list(
      model = "efa('b')*f1 + efa('b')*f2 =~ y1 + y2 + y3 + y4 + y5",
      data = LSAT,
      pat = "efa()",
      fixed = TRUE,
      cls = "lavaanpl_unsupported"
    )
  )
  for (case in cases) {
    fn <- if (is.null(case$fn)) pmlcfa else case$fn
    call_args <- c(
      list(
        case$model,
        if (is.null(case$data)) bfi_400 else case$data,
        std.lv = if (is.null(case$std_lv)) TRUE else case$std_lv,
        do.fit = FALSE
      ),
      case$args
    )
    expect_error(
      do.call(fn, call_args),
      case$pat,
      fixed = isTRUE(case$fixed),
      class = case$cls,
      info = case$pat
    )
  }

  pt_delta <- lavaan::parTable(pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    do.fit = FALSE
  ))
  rv <- which(pt_delta$op == "~~" & pt_delta$lhs == "y1" & pt_delta$rhs == "y1")
  pt_delta$free[rv] <- max(pt_delta$free) + 1L
  pt_delta$ustart[rv] <- NA
  expect_error(
    pmlcfa(
      pt_delta,
      LSAT,
      std.lv = TRUE,
      parameterization = "delta",
      do.fit = FALSE
    ),
    "Free residual variances",
    class = "lavaanpl_unsupported"
  )

  set.seed(1)
  latent <- lavaan::simulateData(
    "f1 =~ .8*y1 + .7*y2 + .6*y3 + .7*y4\n y9 ~ .3*f1 + .2*x1\n y8 ~ .3*x1",
    sample.nobs = 400
  )
  items <- c(paste0("y", 1:4), "y8", "y9")
  for (v in items) {
    latent[[v]] <- cut(latent[[v]], c(-Inf, -.5, .4, Inf), labels = FALSE)
  }
  expect_error(
    pmlsem(
      "f1 =~ y1 + y2 + y3 + y4\n y9 ~ f1\n f1 ~~ y9\n y8 ~ x1",
      data = latent,
      ordered = items,
      do.fit = FALSE
    ),
    "y9 ~~ y8",
    fixed = TRUE,
    class = "lavaanpl_unsupported"
  )
})

#### lavaan snake_case options, duplicate spellings, and wrapper model.type checks ####
local({
  fit <- pmlcfa(
    lsat_model,
    LSAT,
    std_lv = TRUE,
    control = lavaanpl_control("QN"),
    test = "none"
  )
  opts <- lavInspect(fit, "options")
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
    "ceq\\.simple",
    class = "lavaanpl_unsupported"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, std_lv = FALSE, se = "none"),
    "only once",
    class = "lavaanpl_args"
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
    "Duplicate argument spelling",
    class = "lavaanpl_args"
  )
  for (fn in list(pmlcfa, pmlsem, pmlgrowth)) {
    expect_error(
      fn(lsat_model, LSAT, model.type = "sem"),
      "sets.*model\\.type.*itself",
      class = "lavaanpl_args"
    )
  }
})

#### silent = TRUE suppresses warnings/messages and records warnings ####
local({
  expect_warning(
    fit_loud <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      se = "none",
      control = lavaanpl_control("QN", maxeval = 1)
    ),
    "ucminf stopped",
    class = "lavaanpl_convergence",
    strict = TRUE
  )
  expect_true(length(get_lavaanpl_internal(fit_loud, "warnings")) >= 1L)
  expect_true(any(grepl(
    "ucminf stopped",
    get_lavaanpl_internal(fit_loud, "warnings")
  )))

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

  fit_clean <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "none",
    test = "none"
  )
  expect_identical(get_lavaanpl_internal(fit_clean, "warnings"), character())

  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, verbose = TRUE, silent = TRUE),
    class = "lavaanpl_args"
  )
  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, silent = NA),
    class = "lavaanpl_args"
  )
})

#### do.fit = FALSE returns an unfitted lavaan.pl object ####
local({
  unfit <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, do.fit = FALSE)
  expect_inherits(unfit, "lavaan.pl")
  expect_false(lavInspect(unfit, "options")$do.fit)
  expect_false(lavInspect(unfit, "converged"))
  expect_equal(length(coef(unfit)), 10L)
  expect_true(is.data.frame(lavaan::parTable(unfit)))
  expect_true(is.list(lavInspect(unfit, "free")))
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

  expect_error(
    pmlcfa(lsat_model, LSAT, std.lv = TRUE, do.fit = NA),
    class = "lavaanpl_args"
  )

  for (expr in list(
    quote(logLik(unfit)),
    quote(lavaanpl_diagnostics(unfit)),
    quote(plot(unfit)),
    quote(lavScores(unfit)),
    quote(bootstrapLavaan(unfit, R = 2))
  )) {
    expect_error(
      eval(expr),
      class = "lavaanpl_not_fitted",
      info = deparse1(expr)
    )
  }

  fitted <- update(unfit, do.fit = TRUE, se = "none", test = "none")
  expect_true(lavInspect(fitted, "options")$do.fit)
  expect_true(lavInspect(fitted, "converged"))
  expect_error(lavTestLRT(fitted, unfit), class = "lavaanpl_not_fitted")

  err <- tryCatch(get_lavaanpl_internal(1), error = function(e) e)
  expect_inherits(err, "lavaanpl_args")
  expect_silent(capture.output(print(err)))
})
