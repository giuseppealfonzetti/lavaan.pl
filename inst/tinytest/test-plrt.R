source("fixtures/simulate.R")
#### Data and models ####
two_factors <- build_constr_mat(6, 2, "simple")
latent_correlations <- matrix(.3, 2, 2)
diag(latent_correlations) <- 1
items <- sim_data(
  300,
  gen_loadings(two_factors, SEED = 1, LB = .4, UB = .8),
  c(-1, 0.3, 1),
  latent_correlations,
  SEED = 3
)
items_missing <- items
set.seed(4)
for (j in c(2:3, 5:6)) {
  items_missing[
    runif(300) < c(.1, .3, .3, .6)[items[, if (j < 4) 1 else 4] + 1],
    j
  ] <- NA
}
set.seed(5)
datasets <- list(
  available_cases = lavaan.pl:::lavaanpl_data(
    items_missing,
    missing = "available.cases"
  ),
  weights_and_clusters = lavaan.pl:::lavaanpl_data(
    items,
    weights = runif(300, .2, 3),
    cluster = rep(1:40, length.out = 300)
  ),
  complete = lavaan.pl:::lavaanpl_data(items)
)
fits <- lapply(
  datasets,
  function(x)
    lavaan.pl:::fit_lavaanpl(
      x,
      lavaan.pl:::lavaanpl_model(two_factors),
      control = lavaanpl_control("QN")
    )
)
vars <- lapply(fits, lavaan.pl:::compute_var)
tests <- Map(lavaan.pl:::compute_plrt, fits, vars)

#### Helpers ####
saturated <- function(fit, tau, rho, order, scores) {
  cpp_data <- list(
    CAT = fit$data$cat,
    TABLES = TRUE,
    FREQ = fit$data$freq[[1]],
    UFREQ = fit$data$ufreq[[1]],
    STRATA = matrix(0, 0, 1),
    STRATUM = numeric(fit$data$n),
    WEIGHTS = rep(1, fit$data$n),
    Y = fit$data$Y,
    UWEIGHTS = fit$data$uweights
  )
  lavaan.pl:::cpp_saturated(tau, rho, cpp_data, order, scores)
}

implied_correlations <- function(fit, theta) {
  par <- lavaan.pl:::vector_to_matrices(fit$model, theta, fit$data$nthr)[[1]]
  implied <- par$lambda %*% par$psi %*% t(par$lambda)
  implied[upper.tri(implied)]
}

#### The saturated fit is a maximum and the degrees of freedom count pairs and thresholds ####
for (case in names(fits)) {
  local({
    fit <- fits[[case]]
    test <- tests[[case]]
    gradient <- saturated(
      fit,
      test$saturated$tau,
      test$saturated$rho,
      1,
      FALSE
    )$gradient
    expect_true(max(abs(gradient)) / fit$data$n < 1e-6)
    expect_equal(test$model$df, fit$dims$tau + fit$data$pairs - fit$dims$npar)
    expect_equal(test$baseline$df, fit$data$pairs)
  })
}

#### The mean and variance adjustment matches the dense computation ####
for (case in names(fits)) {
  local({
    fit <- fits[[case]]
    test <- tests[[case]]
    n <- fit$data$n
    nthr <- fit$dims$tau
    structural <- (nthr + 1):fit$dims$npar
    at_model <- saturated(
      fit,
      fit$parameter_vector[1:nthr],
      implied_correlations(fit, fit$parameter_vector),
      2,
      TRUE
    )
    hessian_saturated <- rbind(
      cbind(at_model$htt, at_model$htr),
      cbind(t(at_model$htr), diag(at_model$hrr))
    ) /
      n
    scores_saturated <- rbind(at_model$st, at_model$sr)
    if (length(fit$data$cluster)) {
      cluster_totals <- t(rowsum(
        t(scores_saturated) * fit$data$weights,
        fit$data$cluster
      ))
      cluster_totals <- cluster_totals - rowMeans(cluster_totals)
      variability_saturated <- ncol(cluster_totals) /
        (ncol(cluster_totals) - 1) *
        tcrossprod(cluster_totals) /
        n
    } else {
      variability_saturated <- tcrossprod(scores_saturated) / n
    }
    inverse_saturated <- solve(hessian_saturated)
    correlations_information <- solve(inverse_saturated[-(1:nthr), -(1:nthr)])
    p_saturated <- correlations_information %*%
      (inverse_saturated %*% variability_saturated %*% inverse_saturated)[
        -(1:nthr),
        -(1:nthr)
      ]
    inverse_model <- solve(vars[[case]]$H)
    sandwich_model <- (inverse_model %*% vars[[case]]$J %*% inverse_model)[
      structural,
      structural
    ]
    p_model <- solve(inverse_model[structural, structural]) %*% sandwich_model
    jacobian <- numDeriv::jacobian(
      function(x) implied_correlations(fit, x),
      fit$parameter_vector
    )[, structural]
    mean_statistic <- sum(diag(p_saturated)) - sum(diag(p_model))
    variance_statistic <- 2 *
      sum(diag(p_saturated %*% p_saturated)) +
      2 * sum(diag(p_model %*% p_model)) -
      4 *
        sum(diag(
          t(jacobian) %*%
            correlations_information %*%
            jacobian %*%
            sandwich_model %*%
            p_model
        ))
    expect_equal(
      test$model$scaling.factor,
      (variance_statistic / 2) / mean_statistic
    )
    expect_equal(
      test$model$df.scaled,
      mean_statistic^2 / (variance_statistic / 2)
    )
    expect_equal(test$model$stat, 2 * (test$saturated$logl - at_model$ll))
  })
}

#### Closed-form independence thresholds maximise the independence pairwise likelihood ####
for (case in names(fits)) {
  local({
    fit <- fits[[case]]
    test <- tests[[case]]
    gradient <- saturated(
      fit,
      test$independence$tau,
      rep(0, fit$data$pairs),
      1,
      FALSE
    )$gradient
    expect_true(max(abs(gradient[1:fit$dims$tau])) / fit$data$n < 1e-6)
    expect_equal(
      test$baseline$stat,
      2 * (test$saturated$logl - test$independence$logl)
    )
  })
}

#### Nested test of orthogonal factors against correlated factors ####
local({
  fit_correlated <- fits$complete
  fit_orthogonal <- lavaan.pl:::fit_lavaanpl(
    datasets$complete,
    lavaan.pl:::lavaanpl_model(two_factors, psi = diag(2)),
    control = lavaanpl_control("QN")
  )
  nested <- lavaan.pl:::compute_plrt(fit_orthogonal, h1 = fit_correlated)$model
  hj <- lavaan.pl:::cpp_sandwich(
    c(fit_orthogonal$parameter_vector, 0),
    fit_correlated$model$models,
    fit_correlated$cpp_inputs
  )
  inverse_hessian <- solve(hj$H)
  correlation <- fit_correlated$dims$npar
  expect_equal(nested$df, 1)
  expect_equal(
    nested$scaling.factor,
    (inverse_hessian %*% hj$J %*% inverse_hessian)[correlation, correlation] /
      inverse_hessian[correlation, correlation]
  )
  expect_equal(nested$df.scaled, 1)
  expect_equal(nested$stat.scaled, nested$stat / nested$scaling.factor)
  expect_error(
    lavaan.pl:::compute_plrt(fit_correlated, h1 = fit_orthogonal),
    "not nested"
  )
  broken <- fit_orthogonal
  broken$parameter_vector[1] <- NaN
  expect_error(
    lavaan.pl:::compute_plrt(broken, h1 = fit_correlated),
    "not nested",
    class = "lavaanpl_invalid_model"
  )
})

#### A saturated model keeps the unscaled statistic, as lavaan ####
local({
  three <- as.data.frame(items[, 1:3])
  names(three) <- paste0("y", 1:3)
  expect_silent(
    fit <- pmlsem("f =~ y1 + y2 + y3", three, ordered = names(three))
  )
  test <- lavaan.pl:::get_lavaanpl_internal(fit)$plrt$model
  expect_equal(test$df, 0)
  expect_identical(test$stat.scaled, test$stat)
  expect_identical(test$df.scaled, 0)
  expect_true(is.na(test$scaling.factor))
  expect_true(is.na(test$pvalue.scaled))
  scaled <- fit@test$mean.var.adjusted
  expect_identical(scaled$stat, fit@test$standard$stat)
  expect_identical(scaled$stat.group, fit@test$standard$stat.group)
})

#### A misfitting model leaves the adjusted test undefined, as lavaan ####
local({
  six <- as.data.frame(items)
  names(six) <- paste0("y", 1:6)
  expect_warning(
    fit <- pmlsem(
      "f =~ y1 + y2 + y3 + y4 + y5 + y6",
      six,
      ordered = names(six)
    ),
    "undefined",
    class = "lavaanpl_convergence"
  )
  test <- lavaan.pl:::get_lavaanpl_internal(fit)$plrt$model
  expect_true(test$stat > 0)
  expect_true(all(is.na(unlist(
    test[c("stat.scaled", "df.scaled", "scaling.factor", "pvalue.scaled")]
  ))))
})

#### A pooled model is not nested in a multigroup model ####
local({
  set.seed(6)
  pooled_data <- as.data.frame(items)
  names(pooled_data) <- paste0("y", 1:6)
  pooled_data$x <- rnorm(300)
  pooled_data$g <- rep(c("a", "b"), each = 150)
  syntax <- "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6\nf1 + f2 ~ x"
  ordered <- paste0("y", 1:6)
  pooled <- pmlsem(syntax, pooled_data, ordered = ordered)
  grouped <- pmlsem(syntax, pooled_data, ordered = ordered, group = "g")
  expect_error(lavTestLRT(pooled, grouped), "group.equal")
})

#### Nesting on the boundary (fewer factors) is refused ####
local({
  frame <- as.data.frame(items)
  names(frame) <- paste0("y", 1:6)
  one <- suppressWarnings(pmlcfa("f =~ y1 + y2 + y3 + y4 + y5 + y6", frame))
  two <- suppressWarnings(pmlcfa(
    "f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6",
    frame
  ))
  three <- suppressWarnings(pmlcfa(
    "f1 =~ y1 + y2\nf2 =~ y3 + y4\nf3 =~ y5 + y6",
    frame
  ))
  expect_error(
    lavTestLRT(two, one),
    "boundary",
    class = "lavaanpl_invalid_model"
  )
  expect_silent(tryCatch(
    lavTestLRT(three, two),
    lavaanpl_invalid_model = function(e) NULL
  ))
  expect_error(
    lavTestLRT(three, two),
    "boundary",
    class = "lavaanpl_invalid_model"
  )
})

#### anova() falls back to stats for other models ####
local({
  smaller <- lm(mpg ~ wt, mtcars)
  larger <- lm(mpg ~ wt + hp, mtcars)
  expect_equal(lavaan.pl::anova(smaller, larger), stats::anova(smaller, larger))
})

#### A fixed threshold uses the traces over the full parameter vectors ####
local({
  data <- datasets$complete
  names_free <- lavaan.pl:::parameter_names(
    data,
    lavaan.pl:::lavaanpl_model(two_factors)
  )
  fixed_threshold <- matrix(
    replace(numeric(length(names_free)), match("tau[2,1]", names_free), 1),
    1
  )
  fit <- lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_groups(
      list(lavaan.pl:::lavaanpl_model(two_factors)),
      list(A = fixed_threshold, b = -1)
    ),
    control = lavaanpl_control("QN")
  )
  model_vars <- lavaan.pl:::compute_var(fit)
  test <- lavaan.pl:::compute_plrt(fit, model_vars)
  n <- fit$data$n
  nthr <- fit$dims$tau
  constraints <- fit$lincon
  correlations_free <- function(x) {
    implied_correlations(fit, as.vector(constraints$K %*% x + constraints$c))
  }
  theta_free <- fit$parameter_vector[constraints$free_idx]
  at_model <- lavaan.pl:::cpp_saturated(
    fit$parameter_vector[1:nthr],
    correlations_free(theta_free),
    list(
      CAT = fit$data$cat,
      TABLES = TRUE,
      FREQ = fit$data$freq[[1]],
      UFREQ = numeric(0),
      STRATA = matrix(0, 0, 1),
      STRATUM = numeric(fit$data$n),
      WEIGHTS = rep(1, fit$data$n),
      Y = fit$data$Y,
      UWEIGHTS = numeric(0)
    ),
    2,
    TRUE
  )
  hessian_saturated <- rbind(
    cbind(at_model$htt, at_model$htr),
    cbind(t(at_model$htr), diag(at_model$hrr))
  ) /
    n
  p_saturated <- solve(
    hessian_saturated,
    tcrossprod(rbind(at_model$st, at_model$sr)) / n
  )
  p_model <- solve(model_vars$H, model_vars$J)
  jacobian <- rbind(
    constraints$K[1:nthr, ],
    numDeriv::jacobian(correlations_free, theta_free)
  )
  mean_statistic <- sum(diag(p_saturated)) - sum(diag(p_model))
  variance_statistic <- 2 *
    sum(diag(p_saturated %*% p_saturated)) +
    2 * sum(diag(p_model %*% p_model)) -
    4 *
      sum(diag(
        t(jacobian) %*%
          hessian_saturated %*%
          jacobian %*%
          p_model %*%
          p_model %*%
          solve(model_vars$H)
      ))
  expect_equal(test$model$df, nthr + fit$data$pairs - fit$dims$npar)
  expect_equal(
    test$model$scaling.factor,
    (variance_statistic / 2) / mean_statistic
  )
  expect_equal(
    test$model$df.scaled,
    mean_statistic^2 / (variance_statistic / 2)
  )
})

#### Two unconstrained groups: statistic, degrees of freedom and traces add up over groups ####
local({
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(1:2, each = 150)
  )
  fit_two_groups <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    lavaan.pl:::lavaanpl_groups(list(
      lavaan.pl:::lavaanpl_model(two_factors),
      lavaan.pl:::lavaanpl_model(two_factors)
    )),
    control = lavaanpl_control("QN")
  )
  test_separate <- lapply(1:2, function(g) {
    lavaan.pl:::compute_plrt(lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items[data_two_groups$group == g - 1, ]),
      lavaan.pl:::lavaanpl_model(two_factors),
      control = lavaanpl_control("QN")
    ))
  })
  test_two_groups <- lavaan.pl:::compute_plrt(fit_two_groups)
  statistic_and_traces <- function(x) {
    c(
      x$stat,
      x$df,
      x$df.scaled * x$scaling.factor,
      x$df.scaled * x$scaling.factor^2
    )
  }
  for (part in c("model", "baseline")) {
    expect_equal(
      statistic_and_traces(test_two_groups[[part]]),
      statistic_and_traces(test_separate[[1]][[part]]) +
        statistic_and_traces(test_separate[[2]][[part]]),
      tolerance = 1e-6
    )
  }
})

#### Nested test of an equality across groups ####
local({
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(1:2, each = 150)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(
    lavaan.pl:::lavaanpl_model(two_factors),
    lavaan.pl:::lavaanpl_model(two_factors)
  ))
  fit_free <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_two_groups,
    control = lavaanpl_control("QN")
  )
  names_free <- lavaan.pl:::parameter_names(data_two_groups, model_two_groups)
  equal_loadings <- matrix(0, 1, length(names_free))
  equal_loadings[1, match(c("lambda[2,1]", "lambda[2,1].g2"), names_free)] <- c(
    1,
    -1
  )
  fit_equal <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    lavaan.pl:::lavaanpl_groups(
      model_two_groups$models,
      list(A = equal_loadings, b = 0)
    ),
    control = lavaanpl_control("QN")
  )
  nested <- lavaan.pl:::compute_plrt(fit_equal, h1 = fit_free)$model
  pl <- function(fit) {
    lavaan.pl:::cpp_pl(
      fit$parameter_vector,
      fit$model$models,
      fit$cpp_inputs
    )$pl
  }
  expect_equal(nested$df, 1)
  expect_equal(nested$stat, 2 * (pl(fit_free) - pl(fit_equal)))
})
