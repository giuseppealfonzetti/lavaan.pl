source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

three_factors <- build_loadings(9, 3, "simple")
latent_correlations <- matrix(.3, 3, 3)
diag(latent_correlations) <- 1
items <- sim_ordinal_data(
  600,
  gen_loadings(three_factors, seed = 1, lb = .4, ub = .8),
  c(-1, 0.3, 1),
  latent_correlations,
  seed = 3
)
data <- lavaan.pl:::lavaanpl_data(items)
lsat_data <- lavaan.pl:::lavaanpl_data(
  as.matrix(data.frame(lapply(LSAT, as.numeric))) - 1
)
one_factor <- lavaan.pl:::lavaanpl_model(matrix(NA, 5, 1))
items_two_factors <- items[1:300, 4:9]
two_factors <- lavaan.pl:::lavaanpl_model(build_loadings(6, 2, "simple"))

#### fit_lavaanpl() validates inputs, stores results, and dispatches controls ####
local({
  expect_identical(lavaan.pl:::control_method(lavaanpl_control()), "QN")
  for (method in c("SA-QN", "SA", "QN")) {
    expect_identical(
      lavaan.pl:::control_method(lavaanpl_control(method)),
      method,
      info = method
    )
  }

  expect_error(
    lavaan.pl:::fit_lavaanpl(
      items,
      lavaan.pl:::lavaanpl_model(three_factors),
      control = lavaanpl_control("QN")
    ),
    "inherits"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(matrix(NA, 5, 1)),
      control = lavaanpl_control("QN")
    ),
    "data\\$p == model\\$p"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(three_factors),
      start = rep(0, 3),
      control = lavaanpl_control("QN")
    ),
    "length"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      one_factor,
      control = list(MAXEVAL = 5)
    ),
    "inherits"
  )

  model <- lavaan.pl:::lavaanpl_model(three_factors)
  fit <- lavaan.pl:::fit_lavaanpl(data, model, control = lavaanpl_control("QN"))
  vars <- lavaan.pl:::compute_var(fit)
  expect_identical(fit$data, data)
  expect_identical(fit$model$models[[1]], model)
  expect_inherits(fit$control, "lavaanpl_qn_control")
  expect_identical(fit$method, "QN")
  expect_equal(dim(vars$H), c(fit$dims$npar, fit$dims$npar))
  expect_true(all(is.finite(vars$asymptotic_variance)))

  fit_sa <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    one_factor,
    control = lavaanpl_control(
      "SA",
      average_iterations = 20,
      pairs_per_iteration = 2
    )
  )
  expect_warning(
    fit_short <- lavaan.pl:::fit_lavaanpl(
      lsat_data,
      one_factor,
      control = lavaanpl_control("QN", maxeval = 5)
    ),
    "ucminf stopped",
    strict = TRUE
  )
  expect_identical(fit_sa$method, "SA")
  expect_true(fit_short$num_fit$info[["neval"]] <= 5)
})

#### Numerical and analytic Hessians agree ####
local({
  fit <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    one_factor,
    control = lavaanpl_control("QN")
  )
  numerical <- lavaan.pl:::compute_var(fit, numderiv = TRUE)
  expect_equal(numerical$H, lavaan.pl:::compute_var(fit)$H, tolerance = 1e-5)
  expect_true(isSymmetric(numerical$H_full))
})

#### Linear constraints hold at the estimate and invalid constraints are rejected ####
local({
  names_free <- lavaan.pl:::parameter_names(
    data,
    lavaan.pl:::lavaanpl_model(three_factors)
  )
  constraints <- rbind(
    replace(
      numeric(length(names_free)),
      match(c("lambda[2,1]", "lambda[3,1]"), names_free),
      c(1, -1)
    ),
    replace(numeric(length(names_free)), match("tau[4,2]", names_free), 1)
  )
  fit <- lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_groups(
      list(lavaan.pl:::lavaanpl_model(three_factors)),
      list(A = constraints, b = c(0, 0.25))
    ),
    control = lavaanpl_control("QN")
  )
  free_to_full <- fit$lincon$K
  negative_gradient <- function(theta) {
    -lavaan.pl:::cpp_pl(theta, fit$model$models, fit$cpp_inputs, 1L)$gradient /
      data$n
  }
  hessian_numeric <- numDeriv::jacobian(
    function(x) {
      as.vector(crossprod(
        free_to_full,
        negative_gradient(as.vector(free_to_full %*% x + fit$lincon$c))
      ))
    },
    fit$parameter_vector[fit$lincon$free_idx]
  )
  expect_equal(fit$dims$npar, length(names_free) - 2)
  expect_equal(as.vector(constraints %*% fit$parameter_vector), c(0, 0.25))
  expect_true(
    max(abs(crossprod(free_to_full, negative_gradient(fit$parameter_vector)))) <
      1e-5
  )
  expect_equal(
    lavaan.pl:::compute_var(fit)$H,
    (hessian_numeric + t(hessian_numeric)) / 2,
    tolerance = 1e-4
  )

  constraint <- function(positions, values) {
    matrix(replace(numeric(length(names_free)), positions, values), 1)
  }
  equal_loadings <- constraint(
    match(c("lambda[2,1]", "lambda[3,1]"), names_free),
    c(1, -1)
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_groups(
        list(lavaan.pl:::lavaanpl_model(three_factors)),
        list(A = constraint(match("eta[1,2]", names_free), 1), b = 0)
      ),
      control = lavaanpl_control("QN")
    ),
    "latcov"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_groups(
        list(lavaan.pl:::lavaanpl_model(three_factors)),
        list(A = constraint(c(1, 28), c(1, -1)), b = 0)
      ),
      control = lavaanpl_control("QN")
    ),
    "must not involve other parameters"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_groups(
        list(lavaan.pl:::lavaanpl_model(three_factors)),
        list(A = rbind(equal_loadings, equal_loadings), b = c(0, 1))
      ),
      control = lavaanpl_control("QN")
    ),
    "inconsistent"
  )
})

#### Constant weights and missing-data modes agree on complete data ####
local({
  fit <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(items_two_factors),
    two_factors,
    control = lavaanpl_control("QN")
  )
  fit_constant <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(
      items_two_factors,
      weights = rep(2, nrow(items_two_factors))
    ),
    two_factors,
    control = lavaanpl_control("QN")
  )
  expect_equal(fit_constant$parameter_vector, fit$parameter_vector)

  fit_pairwise <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(items_two_factors, missing = "pairwise"),
    two_factors,
    control = lavaanpl_control("QN")
  )
  fit_available <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(items_two_factors, missing = "available.cases"),
    two_factors,
    control = lavaanpl_control("QN")
  )
  expect_equal(fit_pairwise$parameter_vector, fit$parameter_vector)
  expect_equal(fit_available$parameter_vector, fit$parameter_vector)
})

#### Multigroup additivity, cross-group equality, group counts, and group weights ####
local({
  items_first <- items[1:150, 4:9]
  items_second <- items[151:300, 4:9]
  fit_first <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(items_first),
    two_factors,
    control = lavaanpl_control("QN")
  )
  fit_second <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(items_second),
    two_factors,
    control = lavaanpl_control("QN")
  )
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    rbind(items_first, items_second),
    group = rep(c("b", "a"), each = 150)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(
    two_factors,
    two_factors
  ))
  fit_two_groups <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_two_groups,
    control = lavaanpl_control("QN")
  )
  expect_identical(data_two_groups$group, rep(c(0, 1), each = 150))
  expect_equal(
    fit_two_groups$parameter_vector,
    c(fit_first$parameter_vector, fit_second$parameter_vector),
    tolerance = 1e-5
  )
  expect_equal(pl_val(fit_two_groups), pl_val(fit_first) + pl_val(fit_second))
  expect_equal(
    lavaan.pl:::compute_var(fit_two_groups)$asymptotic_variance / 300,
    c(
      lavaan.pl:::compute_var(fit_first)$asymptotic_variance,
      lavaan.pl:::compute_var(fit_second)$asymptotic_variance
    ) /
      150,
    tolerance = 1e-4
  )

  names_free <- lavaan.pl:::parameter_names(data_two_groups, model_two_groups)
  equal_loadings <- matrix(0, 1, length(names_free))
  equal_loadings[1, match(c("lambda[1,1]", "lambda[1,1].g2"), names_free)] <- c(
    1,
    -1
  )
  model_equal <- lavaan.pl:::lavaanpl_groups(
    list(two_factors, two_factors),
    list(A = equal_loadings, b = 0)
  )
  fit_equal <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_equal,
    control = lavaanpl_control("QN")
  )
  expect_equal(
    fit_equal$parameter_vector[match("lambda[1,1]", names_free)],
    fit_equal$parameter_vector[match("lambda[1,1].g2", names_free)]
  )
  expect_equal(fit_equal$dims$npar, fit_two_groups$dims$npar - 1)

  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data_two_groups,
      two_factors,
      control = lavaanpl_control("QN")
    ),
    "groups"
  )
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items_two_factors),
      model_two_groups,
      control = lavaanpl_control("QN")
    ),
    "groups"
  )

  set.seed(2)
  weights <- sample(1:3, 300, replace = TRUE)
  group <- rep(1:2, each = 150)
  fit_weighted <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(
      items_two_factors,
      weights = weights,
      weights_type = "frequency",
      group = group
    ),
    model_two_groups,
    control = lavaanpl_control("QN")
  )
  fit_replicated <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(
      items_two_factors[rep(1:300, weights), ],
      group = group[rep(1:300, weights)]
    ),
    model_two_groups,
    control = lavaanpl_control("QN")
  )
  expect_equal(
    fit_weighted$parameter_vector,
    fit_replicated$parameter_vector,
    tolerance = 1e-6
  )

  if (at_home()) {
    set.seed(3)
    w_des <- runif(300, .2, 3)
    rescaled <- w_des * ifelse(group == 2, 5, 1)
    estimates <- function(w, normalization) {
      d <- lavaan.pl:::lavaanpl_data(
        items_two_factors,
        weights = w,
        group = group,
        weights_normalization = normalization
      )
      lavaan.pl:::fit_lavaanpl(
        d,
        model_equal,
        control = lavaanpl_control("QN")
      )$parameter_vector
    }
    expect_equal(estimates(rescaled, "group"), estimates(w_des, "group"))
    expect_false(isTRUE(all.equal(
      estimates(rescaled, "total"),
      estimates(w_des, "total")
    )))
  }
})

#### Infeasible starts, implied negative error variance warning, and fixed-threshold interpolation ####
local({
  data_sm <- lavaan.pl:::lavaanpl_data(items[1:150, ])
  direct <- lavaan.pl:::lavaanpl_model(three_factors, latcov = "direct")
  fit <- lavaan.pl:::fit_lavaanpl(data_sm, direct)
  expect_true(fit$num_fit$converged)
  start <- fit$parameter_vector
  corr <- lavaan.pl:::parameter_blocks(direct, sum(data_sm$cat - 1)) == "corr"
  start[corr] <- c(-0.9, 0.9, 0.9)
  expect_equal(lavaan.pl:::eval_pl(start, fit)$pl, -Inf)
  nan_start <- fit$parameter_vector
  nan_start[which(corr)[1]] <- NaN
  expect_equal(lavaan.pl:::eval_pl(nan_start, fit)$pl, -Inf)
  expect_warning(
    bad <- lavaan.pl:::fit_lavaanpl(data_sm, direct, start = start),
    "may not be at an optimum",
    strict = TRUE
  )
  expect_false(bad$num_fit$converged)

  bad_lam <- fit$parameter_vector
  lam_idx <- which(
    lavaan.pl:::parameter_blocks(direct, sum(data_sm$cat - 1)) == "lambda"
  )[1L]
  bad_lam[lam_idx] <- 1.5
  expect_warning(
    lavaan.pl:::prepare_initial_values(fit, bad_lam, FALSE),
    "Negative error variances",
    strict = TRUE
  )

  for (case in list(
    list(raw = c(-2, -1, 0, 1, 2), fix = c(NA, -0.5, NA, NA, 1.0)),
    list(raw = c(-1, 0, 1), fix = c(NA, 0.2, NA))
  )) {
    out <- lavaan.pl:::interpolate_fixed_thresholds(case$raw, case$fix)
    expect_equal(out[!is.na(case$fix)], case$fix[!is.na(case$fix)])
    expect_true(all(is.finite(out)))
    expect_true(all(diff(out) > 0))
  }
})
