if (!at_home()) {
  exit_file("Not run on CRAN")
}

#### Data and models ####
source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)
source("fixtures/lavaan-pml-cases.R", local = TRUE)
reference <- readRDS("fixtures/lavaan-pml-reference.rds")
ours <- lapply(lavaan_pml_cases, function(case) {
  suppressWarnings(case(lavaan_pl_fitters))
})
ours_nested <- nested_tests(ours, lavTestLRT)

#### Helpers ####
cases_in <- function(group) {
  names(ours)[startsWith(names(ours), paste0(group, "/"))]
}

expect_matches_reference <- function(
  name,
  fit_measures = NULL,
  est_tolerance = 1e-4
) {
  fit <- ours[[name]]
  ref <- reference$cases[[name]]
  expect_equal(
    parameterEstimates(fit)$est,
    ref$estimates$est,
    tolerance = est_tolerance,
    info = name
  )
  expect_equal(
    parameterEstimates(fit)$se,
    ref$estimates$se,
    tolerance = 1e-3,
    info = name
  )
  expect_equal(
    lavTech(fit, "optim")$logl,
    ref$logl,
    tolerance = 1e-6,
    info = name
  )
  if (length(fit_measures)) {
    expected <- ref$fit_measures[fit_measures]
    if (isTRUE(ref$fit_measures[["df.scaled"]] < 0)) {
      undefined <- grepl("scaled", names(expected)) &
        !startsWith(names(expected), "baseline")
      expected[undefined] <- NA
    }
    expect_equal(
      unclass(fitMeasures(fit, fit_measures)),
      expected,
      tolerance = 1e-3,
      info = name
    )
  }
}

fit_measures_full <- c(
  "chisq",
  "df",
  "chisq.scaled",
  "df.scaled",
  "pvalue.scaled",
  "chisq.scaling.factor",
  "baseline.chisq",
  "baseline.df",
  "baseline.chisq.scaled",
  "cfi.scaled",
  "tli.scaled",
  "rmsea.scaled"
)
fit_measures_short <- c(
  "chisq",
  "chisq.scaled",
  "df.scaled",
  "baseline.chisq.scaled",
  "cfi.scaled"
)

#### The references cover every case ####
expect_identical(names(reference$cases), names(lavaan_pml_cases))

#### Estimates, standard errors, covariance matrix, and log-likelihood ####
for (name in cases_in("grid")) {
  local({
    fit <- ours[[name]]
    ref <- reference$cases[[name]]
    expect_inherits(fit, "lavaan.pl", info = name)
    expect_true(lavInspect(fit, "converged"), info = name)
    expect_identical(
      parameterEstimates(fit)[, 1:3],
      ref$estimates[, 1:3],
      info = name
    )
    expect_matches_reference(name)
    expect_equal(unclass(vcov(fit)), ref$vcov, tolerance = 1e-4, info = name)
    expect_equal(fitted(fit), ref$fitted, tolerance = 1e-4, info = name)
  })
}

#### The inverse Hessian matches lavaan's observed information ####
local({
  fit <- ours[["grid/binary, one factor"]]
  observed_information <- lavaan::lavTech(
    as(fit, "lavaan"),
    "information.observed"
  )
  expect_equal(
    unclass(lavTech(fit, "inverted.information.observed")),
    unname(solve(observed_information)),
    tolerance = 1e-5
  )
})

#### Test statistics and fit measures ####
for (name in paste0("grid/", grid_with_tests)) {
  local({
    fit <- ours[[name]]
    ref <- reference$cases[[name]]
    lav_test <- lavInspect(fit, "test")
    expect_equal(
      lav_test[[1]][c("stat", "df")],
      ref$test[[1]][c("stat", "df")],
      tolerance = 1e-3,
      info = name
    )
    expect_equal(
      lav_test[[2]][c("stat", "df", "pvalue", "scaling.factor")],
      ref$test[[2]][c("stat", "df", "pvalue", "scaling.factor")],
      tolerance = 1e-3,
      info = name
    )
    expect_equal(
      unclass(fitMeasures(fit, fit_measures_full)),
      ref$fit_measures[fit_measures_full],
      tolerance = 1e-3,
      info = name
    )
  })
}

#### Nested tests match lavaan's reference values ####
local({
  for (comparison in c("orthogonal", "equal_loadings")) {
    expect_equal(
      ours_nested[[comparison]],
      reference$nested[[comparison]],
      tolerance = 1e-6,
      info = comparison
    )
  }
  expect_equal(
    lavaan.pl::anova(ours[["nested/correlated"]], ours[["nested/orthogonal"]]),
    lavTestLRT(ours[["nested/correlated"]], ours[["nested/orthogonal"]])
  )
})

#### Missing data ####
local({
  fit_measures <- c(
    "chisq",
    "chisq.scaled",
    "df.scaled",
    "pvalue.scaled",
    "baseline.chisq.scaled",
    "cfi.scaled",
    "tli.scaled"
  )
  for (missing in c("listwise", "pairwise", "available.cases")) {
    name <- paste0("missing/", missing)
    expect_equal(
      lavInspect(ours[[name]], "nobs"),
      reference$cases[[name]]$nobs,
      info = name
    )
    expect_matches_reference(name, fit_measures)
  }
  for (missing in c("pairwise", "available.cases")) {
    orth <- paste0("missing/", missing, ", orthogonal")
    expect_matches_reference(orth, fit_measures)
    lrt <- lavTestLRT(ours[[paste0("missing/", missing)]], ours[[orth]])
    expect_true(
      is.finite(lrt[2, "Chisq diff"]) && lrt[2, "Df diff"] > 0,
      info = orth
    )
  }
})

#### Sampling weights and clusters ####
local({
  for (name in cases_in("weights")) {
    expect_matches_reference(name, fit_measures_short)
  }
  for (name in cases_in("clusters")) {
    expect_matches_reference(name)
  }
})

#### Growth curves ####
expect_matches_reference("growth/linear", fit_measures_short)
expect_matches_reference(
  "growth/covariates",
  c("chisq", "df", "baseline.chisq", "baseline.df")
)

#### Mediation ####
for (name in cases_in("mediation")) {
  expect_matches_reference(
    name,
    c("chisq", "df", "baseline.chisq", "baseline.df")
  )
}
expect_equal(
  lavTech(ours[["mediation/serial"]], "optim")$logl,
  lavTech(ours[["mediation/serial, theta"]], "optim")$logl,
  tolerance = 1e-8
)

#### Linear equality constraints ####
for (name in cases_in("constraints")) {
  expect_matches_reference(name, fit_measures_short)
}

#### Covariates estimates, standard errors, log-likelihood, and unadjusted tests ####
for (name in cases_in("covariates")) {
  local({
    expect_true(lavInspect(ours[[name]], "converged"), info = name)
    expect_identical(
      parameterEstimates(ours[[name]])[, 1:3],
      reference$cases[[name]]$estimates[, 1:3],
      info = name
    )
    expect_matches_reference(
      name,
      if (name != "covariates/clusters") {
        c("chisq", "df", "baseline.chisq", "baseline.df")
      }
    )
  })
}

#### Numeric items estimates, standard errors, log-likelihood, and unadjusted tests ####
for (name in setdiff(cases_in("mixed"), "mixed/pairwise")) {
  local({
    expect_true(lavInspect(ours[[name]], "converged"), info = name)
    expect_identical(
      parameterEstimates(ours[[name]])[, 1:3],
      reference$cases[[name]]$estimates[, 1:3],
      info = name
    )
    expect_matches_reference(
      name,
      c("chisq", "df", "baseline.chisq", "baseline.df")
    )
  })
}

#### Numeric items with missing values match estimates and fit measures (lavaan scores are NA on incomplete rows) ####
local({
  fit <- ours[["mixed/pairwise"]]
  ref <- reference$cases[["mixed/pairwise"]]
  expect_equal(parameterEstimates(fit)$est, ref$estimates$est, tolerance = 1e-4)
  expect_equal(lavTech(fit, "optim")$logl, ref$logl, tolerance = 1e-6)
  expect_equal(
    unclass(fitMeasures(fit, c("chisq", "df", "baseline.chisq"))),
    ref$fit_measures[c("chisq", "df", "baseline.chisq")],
    tolerance = 1e-3
  )
})

#### Under SA every case converges (except known difficult cases) and matches its noise bound ####
local({
  sa_nonconvergent <- c(
    "growth/linear",
    "growth/covariates",
    "mediation/latent",
    "latent covariances/fixed, marker",
    "structural/higher order, marker",
    "multigroup/theta/configural",
    "multigroup/theta/thresholds",
    "multigroup/theta/thresholds_loadings",
    "multigroup/theta/thresholds_loadings_intercepts",
    "multigroup-extra/residual covariances, theta",
    "multigroup-extra/partial invariance"
  )
  sa_fitter <- function(fn) {
    function(...) {
      dots <- list(...)
      dots$ordered <- FALSE
      dots$test <- "none"
      dots$control <- lavaanpl_control("SA")
      do.call(fn, dots)
    }
  }
  stochastic <- list(
    cfa = sa_fitter(pmlcfa),
    sem = sa_fitter(pmlsem),
    growth = sa_fitter(pmlgrowth)
  )
  for (name in names(lavaan_pml_cases)) {
    fit <- suppressWarnings(lavaan_pml_cases[[name]](stochastic))
    engine_fit <- get_lavaanpl_internal(fit)
    expect_identical(engine_fit$method, "SA", info = name)
    if (name %in% sa_nonconvergent) {
      expect_identical(
        lavInspect(fit, "converged"),
        engine_fit$sto_fit$converged,
        info = name
      )
      next
    }
    expect_true(engine_fit$sto_fit$converged, info = name)
    expect_true(lavInspect(fit, "converged"), info = name)
    if (name != "bifactor") {
      exact <- parameterEstimates(ours[[name]])
      use <- !is.na(exact$se) & exact$se > 0
      distance <- max(
        abs(parameterEstimates(fit)$est - exact$est)[use] / exact$se[use]
      )
      expect_true(
        distance <= max(1, 4 * engine_fit$sto_fit$check$noise) + .1,
        info = name
      )
      exact_fit <- get_lavaanpl_internal(ours[[name]])
      engine_distance <- distance_in_se(engine_fit, exact_fit)
      if (
        !any(vapply(
          engine_fit$model$models,
          function(x) anyNA(diag(x$psi)),
          logical(1)
        ))
      ) {
        expect_true(
          abs(engine_fit$sto_fit$check$distance - engine_distance) <
            .1 + .1 * engine_distance,
          info = name
        )
      }
    }
  }
})

#### Equal thresholds give a stationary point of lavaan's objective ####
local({
  fit <- pmlcfa(
    paste(two_factors_four_items, "\nA3 | t*t3\nA4 | t*t3"),
    bfi_600,
    std.lv = TRUE,
    control = lavaanpl_control("QN")
  )
  gradient <- lavTech(fit, "gradient")
  constraints_jacobian <- fit@Model@ceq.JAC
  null_space <- qr.Q(qr(t(constraints_jacobian)), complete = TRUE)[,
    -seq_len(nrow(constraints_jacobian)),
    drop = FALSE
  ]
  expect_true(
    max(abs(crossprod(null_space, gradient))) < 1e-4 * max(abs(gradient))
  )
})

#### Fixed and constrained latent covariances ####
for (name in setdiff(
  cases_in("latent covariances"),
  "latent covariances/free"
)) {
  expect_identical(
    get_lavaanpl_internal(ours[[name]])$model$models[[1]]$latcov,
    "direct",
    info = name
  )
  expect_matches_reference(name, fit_measures_short)
}
local({
  lrt <- lavTestLRT(
    ours[["latent covariances/free"]],
    ours[["latent covariances/zero"]]
  )
  expect_true(is.finite(lrt[2, "Chisq diff"]) && lrt[2, "Df diff"] > 0)
})

#### A bifactor model reaches at least lavaan's log-likelihood ####
expect_true(
  lavTech(ours[["bifactor"]], "optim")$logl >=
    reference$cases[["bifactor"]]$logl - 1e-6
)

#### Several starts reach the higher bifactor optimum ####
local({
  several <- function(...) {
    pmlcfa(
      ...,
      ordered = FALSE,
      control = lavaanpl_control("SA-QN", seed = 1, nstarts = 8)
    )
  }
  fit <- suppressWarnings(lavaan_pml_cases[["bifactor"]](list(cfa = several)))
  expect_equal(
    lavTech(fit, "optim")$logl,
    lavTech(ours[["bifactor"]], "optim")$logl,
    tolerance = 1e-9
  )
  expect_identical(
    length(get_lavaanpl_internal(fit, "sto_fit")$logl_by_start),
    8L
  )
})

#### Residual covariances, structural regressions, and higher-order factors ####
for (name in cases_in("structural")) {
  expect_matches_reference(name, fit_measures_short)
}
local({
  lrt <- lavTestLRT(
    ours[["structural/two regressions"]],
    ours[["structural/equal regressions"]]
  )
  expect_true(is.finite(lrt[2, "Chisq diff"]) && lrt[2, "Df diff"] > 0)
})

#### Multigroup models ####
for (name in cases_in("multigroup")) {
  local({
    fit <- ours[[name]]
    ref <- reference$cases[[name]]
    fit_measures <- c(
      "chisq",
      "df",
      "chisq.scaled",
      "df.scaled",
      "pvalue.scaled",
      "chisq.scaling.factor",
      "baseline.chisq.scaled",
      "cfi.scaled",
      "tli.scaled"
    )
    expect_identical(
      parameterEstimates(fit)[, c("lhs", "op", "rhs", "group")],
      ref$estimates[, c("lhs", "op", "rhs", "group")],
      info = name
    )
    expect_matches_reference(name, fit_measures, est_tolerance = 1e-3)
    expect_equal(
      lapply(lavInspect(fit, "test"), function(x) {
        x[c("stat", "stat.group", "df")]
      }),
      lapply(ref$test, function(x) x[c("stat", "stat.group", "df")]),
      tolerance = if (name == "multigroup/theta/configural") 2e-3 else 1e-3,
      info = name
    )
  })
}

#### Other equality constraints across groups, partial invariance, clusters, and weights within groups ####
for (name in cases_in("multigroup-extra")) {
  local({
    with_test <- !is.null(reference$cases[[name]]$fit_measures)
    expect_matches_reference(
      name,
      if (with_test) fit_measures_short,
      est_tolerance = 1e-3
    )
  })
}

#### The invariance chain ####
local({
  for (parameterization in c("delta", "theta")) {
    level <- function(name) {
      ours[[paste0("multigroup/", parameterization, "/", name)]]
    }
    chain <- lavTestLRT(
      level("configural"),
      level("thresholds"),
      level("thresholds_loadings"),
      level("thresholds_loadings_intercepts")
    )
    comparison <- paste0("invariance_", parameterization)
    expect_equal(
      ours_nested[[comparison]],
      reference$nested[[comparison]],
      tolerance = 1e-6,
      info = comparison
    )
    expect_true(
      all(chain[-1, "Chisq diff"] > 0 & chain[-1, "Df diff"] > 0),
      info = comparison
    )
    expect_error(
      lavTestLRT(level("loadings"), level("thresholds_loadings")),
      "not nested",
      info = comparison
    )
  }
  lrt <- lavTestLRT(
    ours[["multigroup/theta/configural"]],
    ours[["multigroup/theta/loadings"]]
  )
  expect_true(is.finite(lrt[2, "Chisq diff"]) && lrt[2, "Df diff"] > 0)
})
