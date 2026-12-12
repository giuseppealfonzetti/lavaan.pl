#### Fitting functions ####
lavaan_pl_fitters <- list(
  cfa = function(...)
    lavaan.pl::pmlcfa(..., ordered = FALSE, control = lavaanpl_control("QN")),
  sem = function(...)
    lavaan.pl::pmlsem(..., ordered = FALSE, control = lavaanpl_control("QN")),
  growth = function(...)
    lavaan.pl::pmlgrowth(..., ordered = FALSE, control = lavaanpl_control("QN"))
)
lavaan_pml_fitters <- list(
  cfa = function(...) lavaan::cfa(..., estimator = "PML"),
  sem = function(...) lavaan::sem(..., estimator = "PML"),
  growth = function(...) lavaan::growth(..., estimator = "PML")
)

#### Data ####
bfi_sample <- function(items, size) {
  data <- as.data.frame(bfi)
  for (item in items) {
    data[[item]] <- ordered(data[[item]])
  }
  set.seed(1)
  data[complete.cases(data[, items]), ][sample(2000, size), ]
}

eight_items <- c("A1", "A2", "A3", "A4", "C1", "C2", "C3", "C4")
twelve_items <- c(eight_items, "E1", "E2", "E3", "E4")

bfi_weights <- bfi_sample(eight_items, 400)
bfi_weights$w <- runif(400, .2, 3)
bfi_weights$cl <- rep(1:40, length.out = 400)
bfi_weights_missing <- bfi_weights
for (item in c("A2", "A3", "C2", "C3")) {
  bfi_weights_missing[[item]][runif(400) < .15] <- NA
}
bfi_600 <- bfi_sample(eight_items, 600)
bfi_800 <- bfi_sample(twelve_items, 800)

simulated_loadings <- build_constr_mat(12, 2, "simple")
simulated_loadings[is.na(simulated_loadings)] <- c(
  .4,
  .5,
  .6,
  .7,
  .8,
  .9,
  .4,
  .5,
  .6,
  .7,
  .8,
  .9
)
simulated_complete <- sim_data(
  1000,
  simulated_loadings,
  c(-1.5, .5, 1.5),
  matrix(c(1, .6, .6, 1), 2),
  SEED = 4
)
simulated_missing <- simulated_listwise <- simulated_complete
set.seed(5)
missing_probability <- c(.119, .269, .269, .731)
for (j in 2:6) {
  simulated_missing[
    runif(1000) < missing_probability[simulated_complete[, 1] + 1],
    j
  ] <- NA
}
for (j in 8:12) {
  simulated_missing[
    runif(1000) < missing_probability[simulated_complete[, 7] + 1],
    j
  ] <- NA
}
simulated_listwise[, c(2, 8)] <- simulated_missing[, c(2, 8)]
colnames(simulated_missing) <- colnames(simulated_listwise) <- paste0("y", 1:12)
simulated_missing <- as.data.frame(lapply(
  as.data.frame(simulated_missing),
  ordered
))
simulated_listwise <- as.data.frame(lapply(
  as.data.frame(simulated_listwise),
  ordered
))

bfi_groups <- bfi[1:1000, ]
set.seed(3)
bfi_groups$w <- runif(1000, .2, 3)
bfi_groups$cl <- rep(1:40, length.out = 1000)

set.seed(7)
mimic_n <- 800
mimic_data <- data.frame(
  x1 = rbinom(mimic_n, 1, .5),
  x2 = rbinom(mimic_n, 1, .3),
  z1 = rnorm(mimic_n),
  z2 = round(rnorm(mimic_n, 40, 10))
)
mimic_factor <- .5 *
  mimic_data$x1 -
  .3 * mimic_data$x2 +
  .4 * mimic_data$z1 +
  rnorm(mimic_n)
for (j in 1:6) {
  mimic_data[[paste0("y", j)]] <- ordered(findInterval(
    .7 *
      mimic_factor +
      .2 * (j == 1) * mimic_data$x2 +
      rnorm(mimic_n, 0, sqrt(.51)),
    c(-.8, 0, .8)
  ))
}
mimic_missing <- mimic_data
for (j in 2:5) {
  mimic_missing[[paste0("y", j)]][runif(mimic_n) < .15] <- NA
}
mimic_data$w <- runif(mimic_n, .2, 3)
mimic_data$cl <- rep(1:40, length.out = mimic_n)
mimic_data$g <- rep(c("a", "b"), length.out = mimic_n)
mimic_items <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"
mixed_data <- mimic_data[, c("x1", "z1", "w", "cl", "g")]
for (j in 1:6) {
  latent <- .7 * mimic_factor + rnorm(mimic_n, 0, sqrt(.51))
  mixed_data[[paste0("y", j)]] <- if (j <= 2) {
    10 * latent + 5
  } else {
    ordered(findInterval(latent, c(-.8, 0, .8)))
  }
}
mixed_missing <- mixed_data
for (j in c(1, 3, 4)) {
  mixed_missing[[paste0("y", j)]][runif(mimic_n) < .15] <- NA
}
mixed_numeric <- mixed_data
for (j in 3:4) {
  mixed_numeric[[paste0("y", j)]] <- as.numeric(mixed_numeric[[paste0(
    "y",
    j
  )]]) +
    rnorm(mimic_n)
}
growth_data <- lavaan::Demo.growth
for (t in paste0("t", 1:4)) {
  growth_data[[t]] <- ordered(findInterval(growth_data[[t]], c(-1, 1, 3)))
}

#### Models ####
two_factors_three_items <- "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3"
two_factors_four_items <- "A =~ A1 + A2 + A3 + A4\nC =~ C1 + C2 + C3 + C4"
two_factors_five_items <- "A =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3 + C4 + C5"
three_factors_four_items <- "A =~ A1 + A2 + A3 + A4\nC =~ C1 + C2 + C3 + C4\nE =~ E1 + E2 + E3 + E4"
growth_model <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4
t1 | a*t1 + b*t2 + c*t3
t2 | a*t1 + b*t2 + c*t3
t3 | a*t1 + b*t2 + c*t3
t4 | a*t1 + b*t2 + c*t3
i ~ 0*1"
serial_mediation <- "y1 ~ x1\ny2 ~ y1 + x1\ny3 ~ y2"
simulated_model <- "f1 =~ y1 + y2 + y3 + y4 + y5 + y6\nf2 =~ y7 + y8 + y9 + y10 + y11 + y12"
grid <- list(
  "binary, one factor" = list(
    model = "eta =~ y1 + y2 + y3 + y4 + y5",
    data = LSAT,
    std.lv = TRUE
  ),
  "ordinal, std.lv" = list(
    model = "A =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3",
    data = bfi,
    std.lv = TRUE
  ),
  "ordinal, marker" = list(
    model = "A =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3",
    data = bfi,
    std.lv = FALSE
  ),
  "covariance written first" = list(
    model = "A ~~ C\nA =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3",
    data = bfi,
    std.lv = FALSE
  ),
  "orthogonal factors" = list(
    model = "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3\nA ~~ 0*C",
    data = bfi,
    std.lv = TRUE
  ),
  "fixed loading" = list(
    model = "A =~ A1 + A2 + A3\nC =~ 0.6*C1 + C2 + C3",
    data = bfi,
    std.lv = TRUE
  ),
  "cross-loading" = list(
    model = "A =~ A1 + A2 + A3 + C1\nC =~ C1 + C2 + C3",
    data = bfi,
    std.lv = TRUE
  ),
  "equality constraints" = list(
    model = "A =~ A1 + a*A2 + b*A3 + c*A4 + A5\nC =~ C1 + d*C2 + d*C3\na == 0.5*b + 0.25*c",
    data = bfi,
    std.lv = TRUE
  ),
  "defined parameter" = list(
    model = "A =~ A1 + a*A2 + b*A3\nC =~ C1 + C2 + C3\nab := a*b",
    data = bfi,
    std.lv = FALSE
  ),
  "theta, std.lv" = list(
    model = "A =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3",
    data = bfi,
    std.lv = TRUE,
    parameterization = "theta"
  ),
  "theta, marker, residual covariance" = list(
    model = "A =~ A1 + A2 + A3 + A4 + A5\nC =~ C1 + C2 + C3\nA1 ~~ A2",
    data = bfi,
    std.lv = FALSE,
    parameterization = "theta"
  ),
  "latent mean" = list(
    model = "A =~ A1 + A2 + A3 + A4\nA ~ 1\nA1 | 0*t1 + t2 + t3 + t4 + t5",
    data = bfi,
    std.lv = TRUE
  )
)
grid_with_tests <- c(
  "binary, one factor",
  "ordinal, std.lv",
  "ordinal, marker",
  "cross-loading",
  "equality constraints",
  "theta, std.lv",
  "theta, marker, residual covariance",
  "latent mean"
)
group_equal <- list(
  configural = character(0),
  loadings = "loadings",
  thresholds = "thresholds",
  thresholds_loadings = c("thresholds", "loadings"),
  thresholds_loadings_intercepts = c("thresholds", "loadings", "intercepts")
)

#### Cases ####
grid_case <- function(case) {
  parameterization <- if (is.null(case$parameterization)) {
    "delta"
  } else {
    case$parameterization
  }
  function(fit) {
    fit$cfa(
      case$model,
      case$data,
      std.lv = case$std.lv,
      parameterization = parameterization
    )
  }
}

grid_test_case <- function(case) {
  parameterization <- if (is.null(case$parameterization)) {
    "delta"
  } else {
    case$parameterization
  }
  function(fit) {
    fit$cfa(
      case$model,
      case$data,
      std.lv = case$std.lv,
      parameterization = parameterization,
      test = "mean.var.adjusted"
    )
  }
}

multigroup_extra_case <- function(
  model,
  group_equal,
  ...,
  std.lv = TRUE,
  parameterization = "delta",
  test = "mean.var.adjusted"
) {
  function(fit) {
    fit$sem(
      model,
      bfi_groups,
      group = "gender",
      group.equal = group_equal,
      std.lv = std.lv,
      parameterization = parameterization,
      test = test,
      ...
    )
  }
}

multigroup_cases <- function(parameterization) {
  setNames(
    lapply(group_equal, function(equal) {
      function(fit) {
        fit$cfa(
          "A =~ A1 + A2 + A3\nC =~ C1 + C2 + C3",
          bfi[1:1000, ],
          group = "gender",
          group.equal = equal,
          std.lv = parameterization == "delta",
          parameterization = parameterization,
          test = "mean.var.adjusted"
        )
      }
    }),
    paste0("multigroup/", parameterization, "/", names(group_equal))
  )
}

covariate_case <- function(regressions, ..., data = mimic_data) {
  function(fit) {
    fit$sem(
      paste(mimic_items, regressions, sep = "\n"),
      data,
      test = "mean.var.adjusted",
      ...
    )
  }
}

lavaan_pml_cases <- c(
  setNames(lapply(grid, grid_case), paste0("grid/", names(grid))),
  list(
    "mixed/std.lv" = function(fit) {
      fit$cfa(
        mimic_items,
        mixed_data,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "mixed/marker" = function(fit) {
      fit$cfa(mimic_items, mixed_data, test = "mean.var.adjusted")
    },
    "mixed/ordinal marker" = function(fit) {
      fit$cfa(
        "f =~ y3 + y1 + y2 + y4 + y5 + y6",
        mixed_data,
        test = "mean.var.adjusted"
      )
    },
    "mixed/theta" = function(fit) {
      fit$cfa(
        mimic_items,
        mixed_data,
        std.lv = TRUE,
        parameterization = "theta",
        test = "mean.var.adjusted"
      )
    },
    "mixed/residual covariance" = function(fit) {
      fit$cfa(
        paste(mimic_items, "y1 ~~ y3", sep = "\n"),
        mixed_data,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "mixed/two factors" = function(fit) {
      fit$cfa(
        "f1 =~ y1 + y3 + y4\nf2 =~ y2 + y5 + y6",
        mixed_data,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "mixed/pairwise" = function(fit) {
      fit$cfa(
        mimic_items,
        mixed_missing,
        std.lv = TRUE,
        missing = "pairwise",
        test = "mean.var.adjusted"
      )
    },
    "mixed/two groups" = function(fit) {
      fit$cfa(
        mimic_items,
        mixed_data,
        std.lv = TRUE,
        group = "g",
        test = "mean.var.adjusted"
      )
    },
    "mixed/equal loadings" = function(fit) {
      fit$cfa(
        "f =~ y1 + y2 + a*y3 + a*y4 + y5 + y6",
        mixed_data,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "mixed/mostly numeric" = function(fit) {
      fit$cfa(
        mimic_items,
        mixed_numeric,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "mixed/all numeric" = function(fit) {
      fit$cfa(
        "f =~ t1 + t2 + t3 + t4",
        lavaan::Demo.growth,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "covariates/binary, marker" = covariate_case("f ~ x1 + x2"),
    "covariates/binary, std.lv" = covariate_case("f ~ x1 + x2", std.lv = TRUE),
    "covariates/continuous" = covariate_case("f ~ x1 + z1"),
    "covariates/many strata" = covariate_case("f ~ x1 + z2"),
    "covariates/direct effect" = covariate_case("f ~ x1 + x2\ny1 ~ x2"),
    "covariates/direct effect only" = covariate_case("y1 ~ x2 + z1"),
    "covariates/theta" = covariate_case(
      "f ~ x1 + x2",
      parameterization = "theta"
    ),
    "covariates/equal effects" = covariate_case("f ~ b*x1 + b*x2"),
    "covariates/two groups" = covariate_case(
      "f ~ x1 + x2",
      group = "g",
      std.lv = TRUE
    ),
    "covariates/group equal" = covariate_case(
      "f ~ x1 + x2",
      group = "g",
      group.equal = c("loadings", "thresholds")
    ),
    "covariates/pairwise" = covariate_case(
      "f ~ x1 + x2",
      missing = "pairwise",
      data = mimic_missing
    ),
    "growth/linear" = function(fit) {
      fit$growth(growth_model, growth_data, test = "mean.var.adjusted")
    },
    "growth/covariates" = function(fit) {
      fit$growth(
        paste(growth_model, "i + s ~ x1 + x2", sep = "\n"),
        growth_data,
        test = "mean.var.adjusted"
      )
    },
    "mediation/simple" = function(fit) {
      fit$sem(
        "y1 ~ a*x1\ny2 ~ b*y1 + c*x1\nab := a*b",
        mimic_data,
        test = "mean.var.adjusted"
      )
    },
    "mediation/serial" = function(fit) {
      fit$sem(serial_mediation, mimic_data, test = "mean.var.adjusted")
    },
    "mediation/serial, theta" = function(fit) {
      fit$sem(
        serial_mediation,
        mimic_data,
        parameterization = "theta",
        test = "mean.var.adjusted"
      )
    },
    "mediation/equal paths" = function(fit) {
      fit$sem(
        "y1 ~ x1\ny2 ~ b*y1\ny3 ~ b*y2 + x1",
        mimic_data,
        test = "mean.var.adjusted"
      )
    },
    "mediation/latent" = function(fit) {
      fit$sem(
        "f =~ y4 + y5 + y6\ny1 ~ x1\nf ~ y1\ny2 ~ f + y1",
        mimic_data,
        test = "mean.var.adjusted"
      )
    },
    "covariates/clusters" = function(fit) {
      fit$sem(
        paste(mimic_items, "f ~ x1 + x2", sep = "\n"),
        mimic_data,
        test = "none",
        cluster = "cl"
      )
    }
  ),
  setNames(
    lapply(grid[grid_with_tests], grid_test_case),
    paste0("tests/", grid_with_tests)
  ),
  list(
    "nested/correlated" = function(fit) {
      fit$cfa(
        two_factors_five_items,
        bfi,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "nested/orthogonal" = function(fit) {
      fit$cfa(
        two_factors_five_items,
        bfi,
        std.lv = TRUE,
        orthogonal = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "nested/equal loadings" = function(fit) {
      fit$cfa(
        "A =~ A1 + a*A2 + a*A3 + A4 + A5\nC =~ C1 + b*C2 + b*C3 + C4 + C5",
        bfi,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "missing/listwise" = function(fit) {
      fit$cfa(
        simulated_model,
        simulated_listwise,
        std.lv = TRUE,
        missing = "listwise",
        test = "mean.var.adjusted"
      )
    },
    "missing/pairwise" = function(fit) {
      fit$cfa(
        simulated_model,
        simulated_missing,
        std.lv = TRUE,
        missing = "pairwise",
        test = "mean.var.adjusted"
      )
    },
    "missing/available.cases" = function(fit) {
      fit$cfa(
        simulated_model,
        simulated_missing,
        std.lv = TRUE,
        missing = "available.cases",
        test = "mean.var.adjusted"
      )
    },
    "missing/pairwise, orthogonal" = function(fit) {
      fit$cfa(
        simulated_model,
        simulated_missing,
        std.lv = TRUE,
        orthogonal = TRUE,
        missing = "pairwise",
        test = "mean.var.adjusted"
      )
    },
    "missing/available.cases, orthogonal" = function(fit) {
      fit$cfa(
        simulated_model,
        simulated_missing,
        std.lv = TRUE,
        orthogonal = TRUE,
        missing = "available.cases",
        test = "mean.var.adjusted"
      )
    },
    "weights/design" = function(fit) {
      fit$cfa(
        two_factors_four_items,
        bfi_weights,
        std.lv = TRUE,
        test = "mean.var.adjusted",
        sampling.weights = "w"
      )
    },
    "weights/frequency" = function(fit) {
      fit$cfa(
        two_factors_four_items,
        bfi_weights,
        std.lv = TRUE,
        test = "mean.var.adjusted",
        sampling.weights = "w",
        sampling.weights.type = "frequency"
      )
    },
    "weights/missing" = function(fit) {
      fit$cfa(
        two_factors_four_items,
        bfi_weights_missing,
        std.lv = TRUE,
        test = "mean.var.adjusted",
        sampling.weights = "w",
        missing = "pairwise"
      )
    },
    "clusters/clusters" = function(fit) {
      fit$cfa(
        two_factors_four_items,
        bfi_weights,
        std.lv = TRUE,
        test = "none",
        cluster = "cl"
      )
    },
    "clusters/weights and clusters" = function(fit) {
      fit$cfa(
        two_factors_four_items,
        bfi_weights,
        std.lv = TRUE,
        test = "none",
        sampling.weights = "w",
        cluster = "cl"
      )
    },
    "constraints/linear" = function(fit) {
      fit$cfa(
        "A =~ A1 + a*A2 + b*A3 + A4\nC =~ C1 + C2 + C3 + C4\na == 0.5*b + 0.1",
        bfi_600,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "constraints/fixed threshold" = function(fit) {
      fit$cfa(
        paste(two_factors_four_items, "\nA1 | -0.4*t1"),
        bfi_600,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "constraints/equal variances" = function(fit) {
      fit$cfa(
        paste(two_factors_four_items, "\nA ~~ v*A\nC ~~ v*C"),
        bfi_600,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "constraints/variance ratio" = function(fit) {
      fit$cfa(
        paste(two_factors_four_items, "\nA ~~ v1*A\nC ~~ v2*C\nv1 == 2*v2"),
        bfi_600,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/free" = function(fit) {
      fit$cfa(
        three_factors_four_items,
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/zero" = function(fit) {
      fit$cfa(
        paste(three_factors_four_items, "\nA ~~ 0*E"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/fixed" = function(fit) {
      fit$cfa(
        paste(three_factors_four_items, "\nA ~~ 0.3*C"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/equal" = function(fit) {
      fit$cfa(
        paste(three_factors_four_items, "\nA ~~ r*C\nA ~~ r*E"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/fixed, marker" = function(fit) {
      fit$cfa(
        paste(three_factors_four_items, "\nA ~~ 0.1*E"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "latent covariances/equal, marker" = function(fit) {
      fit$cfa(
        paste(three_factors_four_items, "\nA ~~ r*C\nA ~~ r*E"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "bifactor" = function(fit) {
      fit$cfa(
        paste(
          three_factors_four_items,
          "\nG =~ A1 + A2 + C1 + C2 + E1 + E2\nG ~~ 0*A\nG ~~ 0*C\nG ~~ 0*E"
        ),
        bfi_800,
        std.lv = TRUE
      )
    },
    "structural/residual covariances" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nA1 ~~ A2\nC1 ~~ E1"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "structural/residual covariances, marker" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nA1 ~~ A2\nC1 ~~ E1"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "structural/regressions" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nC ~ A\nE ~ A + C"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "structural/regressions, marker" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nC ~ A\nE ~ A + C"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "structural/two regressions, marker" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nE ~ A + C"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    },
    "structural/two regressions" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nE ~ A + C"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "structural/equal regressions" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nE ~ b*A + b*C"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "structural/regressions and residual covariance" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nC ~ A\nE ~ A + C\nA1 ~~ A2"),
        bfi_800,
        std.lv = TRUE,
        test = "mean.var.adjusted"
      )
    },
    "structural/higher order, marker" = function(fit) {
      fit$sem(
        paste(three_factors_four_items, "\nG =~ A + C + E"),
        bfi_800,
        std.lv = FALSE,
        test = "mean.var.adjusted"
      )
    }
  ),
  multigroup_cases("delta"),
  multigroup_cases("theta"),
  list(
    "multigroup-extra/latent variances" = multigroup_extra_case(
      two_factors_three_items,
      c("loadings", "lv.variances")
    ),
    "multigroup-extra/latent covariances" = multigroup_extra_case(
      two_factors_three_items,
      c("loadings", "lv.covariances")
    ),
    "multigroup-extra/latent variances and covariances, marker" = multigroup_extra_case(
      two_factors_three_items,
      c("loadings", "lv.variances", "lv.covariances"),
      std.lv = FALSE
    ),
    "multigroup-extra/means" = multigroup_extra_case(
      two_factors_three_items,
      c("thresholds", "loadings", "intercepts", "means")
    ),
    "multigroup-extra/residuals" = multigroup_extra_case(
      two_factors_three_items,
      c("thresholds", "loadings", "residuals")
    ),
    "multigroup-extra/residuals, theta" = multigroup_extra_case(
      two_factors_three_items,
      c("thresholds", "loadings", "residuals"),
      parameterization = "theta"
    ),
    "multigroup-extra/residual covariances, theta" = multigroup_extra_case(
      paste(two_factors_three_items, "\nA1 ~~ A2"),
      c("thresholds", "loadings", "residuals", "residual.covariances"),
      parameterization = "theta"
    ),
    "multigroup-extra/regressions" = multigroup_extra_case(
      paste(two_factors_three_items, "\nC ~ A"),
      c("loadings", "regressions")
    ),
    "multigroup-extra/partial invariance" = multigroup_extra_case(
      two_factors_three_items,
      c("thresholds", "loadings"),
      group.partial = "A =~ A2"
    ),
    "multigroup-extra/clusters" = multigroup_extra_case(
      two_factors_three_items,
      "loadings",
      cluster = "cl",
      test = "none"
    ),
    "multigroup-extra/weights normalised within groups" = multigroup_extra_case(
      two_factors_three_items,
      c("thresholds", "loadings"),
      sampling.weights = "w",
      sampling.weights.normalization = "group",
      test = "none"
    )
  )
)

#### Summaries ####
pml_summary <- function(fit, with_vcov) {
  estimates <- parameterEstimates(fit)
  list(
    estimates = estimates[, intersect(
      c("lhs", "op", "rhs", "group", "est", "se"),
      names(estimates)
    )],
    vcov = if (with_vcov) unclass(vcov(fit)),
    fitted = fitted(fit),
    logl = fit@optim$logl,
    nobs = lavaan::lavInspect(fit, "nobs"),
    test = lapply(fit@test, function(x) {
      x[intersect(
        names(x),
        c("stat", "stat.group", "df", "pvalue", "scaling.factor")
      )]
    }),
    fit_measures = if (!identical(fit@Options$test, "none")) {
      unclass(fitMeasures(fit))
    }
  )
}

nested_tests <- function(fits, lrt) {
  columns <- c("Df", "PL_AIC", "PL_BIC", "Chisq")
  chain <- function(parameterization) {
    level <- function(name) {
      fits[[paste0("multigroup/", parameterization, "/", name)]]
    }
    lrt(
      level("configural"),
      level("thresholds"),
      level("thresholds_loadings"),
      level("thresholds_loadings_intercepts")
    )
  }
  lapply(
    list(
      orthogonal = lrt(
        fits[["nested/correlated"]],
        fits[["nested/orthogonal"]]
      ),
      equal_loadings = lrt(
        fits[["nested/correlated"]],
        fits[["nested/equal loadings"]]
      ),
      invariance_delta = chain("delta"),
      invariance_theta = chain("theta")
    ),
    function(x) unlist(x[, columns])
  )
}
