source("fixtures/simulate.R")
if (!at_home()) {
  exit_file("Not run on CRAN")
}

#### Data and models ####
p <- 40
q <- 4
n <- 1000
loadings_structure <- build_constr_mat(p, q, "simple")
loadings_markers <- replace(loadings_structure, cbind(seq(1, p, p / q), 1:q), 1)
latent_correlations <- matrix(.3, q, q)
diag(latent_correlations) <- 1
items <- sim_data(
  n,
  gen_loadings(loadings_structure, SEED = 1, LB = .4, UB = .8),
  c(-1.2, 0, 1.2),
  latent_correlations,
  SEED = 2
)
data <- lavaan.pl:::lavaanpl_data(items)
model <- lavaan.pl:::lavaanpl_model(loadings_structure)
fit_pml <- lavaan.pl:::fit_lavaanpl(
  data,
  model,
  control = lavaanpl_control("QN")
)
fit_sa <- lavaan.pl:::fit_lavaanpl(
  data,
  model,
  control = lavaanpl_control("SA")
)
epoch_length <- fit_sa$sto_fit$epoch_length

#### Helpers ####
distance_in_se <- function(fit_sa, fit_pml) {
  se <- sqrt(
    lavaan.pl:::compute_var(fit_pml)$asymptotic_variance / fit_pml$data$n
  )
  difference <- abs(
    lavaan.pl:::transform_parameters(
      fit_sa$model,
      fit_sa$parameter_vector,
      fit_sa$data$nthr
    ) -
      lavaan.pl:::transform_parameters(
        fit_pml$model,
        fit_pml$parameter_vector,
        fit_pml$data$nthr
      )
  )
  max((difference / se)[se > 0])
}

#### SA estimates are within one standard error of PML, including under marker scaling ####
local({
  fit_marker <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_model(loadings_markers, psi = matrix(NA, q, q)),
    control = lavaanpl_control("SA")
  ))
  fit_marker_pml <- lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_model(loadings_markers, psi = matrix(NA, q, q)),
    control = lavaanpl_control("QN")
  )
  expect_true(distance_in_se(fit_marker, fit_marker_pml) < 1)
  expect_true(fit_sa$sto_fit$converged)
  expect_true(distance_in_se(fit_sa, fit_pml) < 1)
})

#### SA uses SQN preconditioning and batch-means stopped Polyak-Ruppert averaging ####
local({
  expect_identical(fit_sa$sto_fit$gain, "sqn")
  expect_false(fit_sa$sto_fit$fisher_computed)
  expect_true(fit_sa$sto_fit$sqn_pairs > 0L)
  expect_equal(
    fit_sa$sto_fit$burn_iterations,
    8L * as.integer(ceiling(1 / fit_sa$sto_fit$eta0))
  )
  expect_true(fit_sa$sto_fit$batch_means$stopped)
  expect_true(fit_sa$sto_fit$batch_means$batches >= 4L)
  expect_true(fit_sa$sto_fit$batch_means$batch_size >= 1L)
  expect_true(fit_sa$sto_fit$batch_means$ratio <= fit_sa$control$tol)

  fit_tight <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA", tol = 0.4)
  )
  expect_true(fit_tight$sto_fit$averaged >= fit_sa$sto_fit$averaged)

  fit_diag <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA", sqn_memory = 0, average_iterations = 200)
  )
  expect_true(fit_diag$sto_fit$gain %in% c("block_fisher", "diagonal_fisher"))
  expect_identical(fit_diag$sto_fit$sqn_pairs, 0L)
  expect_identical(fit_diag$sto_fit$pinned_pairs, 0L)

  fit_lsat_m0 <- pmlcfa(
    "f =~ y1 + y2 + y3 + y4 + y5",
    LSAT,
    std.lv = FALSE,
    control = lavaanpl_control("SA", sqn_memory = 0)
  )
  expect_true(lavaan::lavInspect(fit_lsat_m0, "converged"))

  fit_capped <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA", burn_iterations = 80, average_iterations = 60)
  )
  expect_identical(fit_capped$sto_fit$burn_iterations, 80L)
  expect_identical(fit_capped$sto_fit$averaged, 60L)
  expect_true(fit_capped$sto_fit$batch_means$fixed)
})

#### SA is reproducible with a fixed seed and changes with another seed ####
local({
  expect_identical(
    lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA")
    )$parameter_vector,
    fit_sa$parameter_vector
  )
  expect_false(identical(
    lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", seed = 7)
    )$parameter_vector,
    fit_sa$parameter_vector
  ))
})

#### A fixed averaged phase lasts average_iterations iterations, and hitting the cap warns ####
local({
  expect_equal(epoch_length, ceiling(fit_sa$data$pairs / 16))
  fit_fixed <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA", average_iterations = 250)
  )
  expect_equal(fit_fixed$sto_fit$averaged, 250L)
  expect_equal(
    fit_fixed$sto_fit$iterations,
    fit_fixed$sto_fit$burn_iterations + 250L
  )
  expect_equal(tail(fit_fixed$sto_fit$path$phase, 1), 3)

  expect_warning(
    fit_cap <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", tol = 1e-6, burn_iterations = 100)
    ),
    "iteration cap"
  )
  expect_true(fit_cap$sto_fit$batch_means$capped)
})

#### The optimisation noise is the pair-selection covariance over the averaged iterations ####
local({
  vars <- lavaan.pl:::compute_var(fit_sa)
  pairs <- fit_sa$data$pairs
  pairs_per_iteration <- fit_sa$control$pairs_per_iteration
  hj <- lavaan.pl:::cpp_sandwich(
    fit_sa$parameter_vector,
    fit_sa$model$models,
    fit_sa$cpp_inputs,
    TRUE
  )
  pair_selection <- (pairs - pairs_per_iteration) /
    (pairs_per_iteration * (pairs - 1)) *
    (pairs * hj$pairvar / n^2 - tcrossprod(hj$gradient / n))
  inverse_hessian <- solve(vars$H)
  expect_equal(
    vars$noise,
    inverse_hessian %*%
      pair_selection %*%
      inverse_hessian /
      fit_sa$sto_fit$averaged
  )
  expect_true(all(
    eigen(vars$noise, symmetric = TRUE, only.values = TRUE)$values > -1e-12
  ))
  expect_equal(
    vars$optimisation_noise,
    diag(vars$tr_jacob %*% vars$noise %*% t(vars$tr_jacob))
  )
  expect_null(lavaan.pl:::compute_var(fit_pml)$noise)
})

#### The optimisation noise matches the spread of SA estimates across seeds in two groups, and is not overconfident by default ####
local({
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(1:2, each = n / 2)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(model, model))
  optimum <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_two_groups,
    control = lavaanpl_control("QN")
  )$parameter_vector
  trace_ratio <- function(average_iterations) {
    fits <- lapply(1:10, function(seed) {
      suppressWarnings(lavaan.pl:::fit_lavaanpl(
        data_two_groups,
        model_two_groups,
        control = lavaanpl_control(
          "SA",
          seed = seed,
          average_iterations = average_iterations
        )
      ))
    })
    deviations <- t(vapply(
      fits,
      function(fit) fit$parameter_vector - optimum,
      numeric(length(optimum))
    ))
    mean_noise <- mean(vapply(
      fits,
      function(fit) sum(diag(lavaan.pl:::compute_var(fit)$noise)),
      numeric(1)
    ))
    sum(colMeans(deviations^2)) / mean_noise
  }
  long <- trace_ratio(2000L)
  expect_true(long > 0.6 && long < 1.5)
  expect_true(trace_ratio(NULL) < 1.5)
})

#### Linear constraints hold exactly ####
local({
  names_free <- lavaan.pl:::parameter_names(data, model)
  constraints <- rbind(
    replace(
      numeric(length(names_free)),
      match(c("lambda[2,1]", "lambda[3,1]"), names_free),
      c(1, -1)
    ),
    replace(numeric(length(names_free)), match("tau[4,2]", names_free), 1)
  )
  model_constrained <- lavaan.pl:::lavaanpl_groups(
    list(lavaan.pl:::lavaanpl_model(loadings_structure)),
    list(A = constraints, b = c(0, 0.25))
  )
  fit_constrained <- lavaan.pl:::fit_lavaanpl(
    data,
    model_constrained,
    control = lavaanpl_control("SA")
  )
  expect_equal(
    as.vector(constraints %*% fit_constrained$parameter_vector),
    c(0, 0.25)
  )
  expect_true(
    distance_in_se(
      fit_constrained,
      lavaan.pl:::fit_lavaanpl(
        data,
        model_constrained,
        control = lavaanpl_control("QN")
      )
    ) <
      1
  )
})

#### Direct covariances, structural models and the theta parameterization are as close to PML as their noise explains ####
local({
  regressions <- matrix(0, q, q)
  regressions[2, 1] <- regressions[3, 2] <- NA
  residual_covariances <- matrix(0, p, p)
  residual_covariances[1, 2] <- residual_covariances[2, 1] <- NA
  for (other_model in list(
    lavaan.pl:::lavaanpl_model(loadings_structure, latcov = "direct"),
    lavaan.pl:::lavaanpl_model(
      loadings_structure,
      psi = diag(q),
      beta = regressions,
      theta = residual_covariances
    ),
    lavaan.pl:::lavaanpl_model(loadings_structure, parameterization = "theta")
  )) {
    fit_other <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
      data,
      other_model,
      control = lavaanpl_control("SA")
    ))
    expect_true(fit_other$sto_fit$converged)
    expect_true(
      distance_in_se(
        fit_other,
        lavaan.pl:::fit_lavaanpl(
          data,
          other_model,
          control = lavaanpl_control("QN")
        )
      ) <=
        max(1, 4 * fit_other$sto_fit$check$noise)
    )
  }
})

#### Two groups with mixed delta and theta parameterisations are within one standard error ####
local({
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(1:2, each = n / 2)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(
    lavaan.pl:::lavaanpl_model(loadings_structure),
    lavaan.pl:::lavaanpl_model(loadings_structure, parameterization = "theta")
  ))
  fit_two_groups <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_two_groups,
    control = lavaanpl_control("SA")
  )
  expect_true(fit_two_groups$sto_fit$converged)
  expect_true(
    distance_in_se(
      fit_two_groups,
      lavaan.pl:::fit_lavaanpl(
        data_two_groups,
        model_two_groups,
        control = lavaanpl_control("QN")
      )
    ) <
      1
  )
})

#### Two groups are within one standard error ####
local({
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(1:2, each = n / 2)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(
    lavaan.pl:::lavaanpl_model(loadings_structure),
    lavaan.pl:::lavaanpl_model(loadings_structure)
  ))
  fit_two_groups <- lavaan.pl:::fit_lavaanpl(
    data_two_groups,
    model_two_groups,
    control = lavaanpl_control("SA")
  )
  expect_true(fit_two_groups$sto_fit$converged)
  expect_true(
    distance_in_se(
      fit_two_groups,
      lavaan.pl:::fit_lavaanpl(
        data_two_groups,
        model_two_groups,
        control = lavaanpl_control("QN")
      )
    ) <
      1
  )
})

#### Starting values outside the parameter space are rejected ####
local({
  first_lambda <- which(
    lavaan.pl:::parameter_blocks(model, sum(data$cat - 1)) == "lambda"
  )[1L]
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA"),
      start = replace(fit_pml$parameter_vector, first_lambda, 5)
    ),
    "outside the parameter space"
  )
})

#### pmlcfa() with SA adds the optimisation noise to the covariance matrix ####
local({
  colnames(items) <- paste0("y", 1:p)
  items_ordered <- as.data.frame(lapply(as.data.frame(items), ordered))
  syntax <- paste(
    sapply(1:q, function(h) {
      paste0(
        "f",
        h,
        " =~ ",
        paste0("y", which(is.na(loadings_structure[, h])), collapse = " + ")
      )
    }),
    collapse = "\n"
  )
  fit <- pmlcfa(
    syntax,
    items_ordered,
    std.lv = TRUE,
    control = lavaanpl_control("SA")
  )
  template <- lavaan::cfa(
    syntax,
    items_ordered,
    std.lv = TRUE,
    estimator = "PML",
    se = "robust.huber.white",
    information = "observed",
    test = "none",
    do.fit = FALSE
  )
  without_noise <- lavaan.pl:::create_lav_from_lavaanpl(
    fit@external$lavaanpl_internal,
    modifyList(get_lavaanpl_internal(fit, "vars"), list(noise = NULL)),
    template
  )
  expect_true(lavaan::lavInspect(fit, "converged"))
  expect_true(all(is.finite(lavaan::parameterEstimates(fit)$se)))
  expect_true(all(diag(lavaan::vcov(fit)) >= diag(lavaan::vcov(without_noise))))
  expect_true(any(diag(lavaan::vcov(fit)) > diag(lavaan::vcov(without_noise))))
  expect_equal(
    attr(fit@vcov$vcov, "E.inv"),
    attr(without_noise@vcov$vcov, "E.inv")
  )
})

#### SA handles available cases ####
local({
  items_missing <- unname(items)
  set.seed(6)
  for (h in 1:q) {
    indicators <- which(is.na(loadings_structure[, h]))
    for (j in indicators[-1]) {
      items_missing[
        runif(n) < c(.1, .25, .25, .5)[items[, indicators[1]] + 1],
        j
      ] <- NA
    }
  }
  data_missing <- lavaan.pl:::lavaanpl_data(
    items_missing,
    missing = "available.cases"
  )
  expect_true(
    distance_in_se(
      lavaan.pl:::fit_lavaanpl(
        data_missing,
        model,
        control = lavaanpl_control("SA")
      ),
      lavaan.pl:::fit_lavaanpl(
        data_missing,
        model,
        control = lavaanpl_control("QN")
      )
    ) <
      1
  )
})

#### QN is the default of lavaan.pl:::fit_lavaanpl(), pmlcfa() and pmlsem() ####
local({
  expect_identical(lavaan.pl:::fit_lavaanpl(data, model)$method, "QN")
  mimic <- as.data.frame(lapply(as.data.frame(items[, 1:6]), ordered))
  names(mimic) <- paste0("y", 1:6)
  for (fit in list(
    lavaan.pl::pmlcfa("f =~ y1 + y2 + y3 + y4 + y5 + y6", mimic),
    lavaan.pl::pmlsem("f =~ y1 + y2 + y3 + y4 + y5 + y6", mimic)
  )) {
    expect_identical(fit@external$lavaanpl_internal$method, "QN")
    expect_identical(fit@Options$optim.method, "nlminb")
    expect_true(lavaan::lavInspect(fit, "converged"))
  }
})

#### The end-of-run check stores the variance, predicts the distance and invalidates on a new estimate ####
local({
  vars <- lavaan.pl:::compute_var(fit_sa)
  expect_true(fit_sa$sto_fit$check$done)
  expect_true(fit_sa$sto_fit$check$pd)
  expect_identical(vars, fit_sa$vars)
  expect_equal(max(vars$distance), fit_sa$sto_fit$check$distance)
  moved_vars <- lavaan.pl:::compute_var(replace(
    fit_sa,
    "parameter_vector",
    list(fit_sa$parameter_vector + 0.02)
  ))
  gradient <- lavaan.pl:::cpp_pl(
    fit_sa$parameter_vector + 0.02,
    fit_sa$model$models,
    fit_sa$cpp_inputs,
    1L
  )$gradient
  expect_equal(
    moved_vars$step,
    abs(as.vector(moved_vars$tr_jacob %*% solve(moved_vars$H, gradient))) / n,
    tolerance = 1e-8
  )
  se_pml <- sqrt(lavaan.pl:::compute_var(fit_pml)$asymptotic_variance / n)
  true_distance <- abs(
    lavaan.pl:::transform_parameters(
      fit_sa$model,
      fit_sa$parameter_vector,
      fit_sa$data$nthr
    ) -
      lavaan.pl:::transform_parameters(
        fit_pml$model,
        fit_pml$parameter_vector,
        fit_pml$data$nthr
      )
  ) /
    se_pml
  expect_true(abs(max(vars$distance) - max(true_distance[se_pml > 0])) < .05)
  moved <- replace(
    fit_sa,
    "parameter_vector",
    list(fit_sa$parameter_vector + 1e-3)
  )
  expect_false(identical(lavaan.pl:::compute_var(moved)$H, vars$H))
  expect_true(max(lavaan.pl:::compute_var(fit_pml)$distance) < 1e-2)
})

#### The noise vanishes when every iteration uses all the pairs ####
local({
  small <- lavaan.pl:::lavaanpl_data(items[, 1:5])
  fit_all <- lavaan.pl:::fit_lavaanpl(
    small,
    lavaan.pl:::lavaanpl_model(build_constr_mat(5, 1, "simple")),
    control = lavaanpl_control("SA")
  )
  expect_equal(fit_all$sto_fit$epoch_length, 1)
  expect_equal(
    lavaan.pl:::compute_var(fit_all)$optimisation_noise,
    rep(0, length(fit_all$parameter_vector))
  )
})

#### Multi-group metric invariance with marker scaling uses projected blocks and pooled scale pairs ####
local({
  mg_dat <- as.data.frame(LSAT)
  mg_dat$g <- rep(1:2, length.out = nrow(mg_dat))
  fit_mg_sa <- pmlcfa(
    "f =~ y1 + y2 + y3 + y4 + y5",
    mg_dat,
    group = "g",
    group.equal = "loadings",
    std.lv = FALSE,
    control = lavaanpl_control("SA")
  )
  fit_mg_qn <- pmlcfa(
    "f =~ y1 + y2 + y3 + y4 + y5",
    mg_dat,
    group = "g",
    group.equal = "loadings",
    std.lv = FALSE,
    control = lavaanpl_control("QN")
  )
  int_sa <- get_lavaanpl_internal(fit_mg_sa)
  int_qn <- get_lavaanpl_internal(fit_mg_qn)
  expect_true(int_sa$sto_fit$converged)
  expect_true(int_sa$sto_fit$pinned_pairs >= 1L)
  expect_true(distance_in_se(int_sa, int_qn) < 1)
})

#### The fixed iteration lengths of each phase are respected ####
local({
  small <- lavaan.pl:::lavaanpl_data(items[, 1:6])
  model_small <- lavaan.pl:::lavaanpl_model(build_constr_mat(6, 1, "simple"))
  start <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("QN", maxeval = 1)
  ))$init
  start[
    lavaan.pl:::parameter_blocks(model_small, sum(small$cat - 1)) == "lambda"
  ] <- .01
  fit_default <- lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("SA"),
    start = start
  )
  expect_equal(fit_default$sto_fit$pairs_per_iteration, 15)
  expect_equal(fit_default$sto_fit$epoch_length, 1)
  expect_equal(fit_default$sto_fit$burn_iterations, 40L)
  fit_capped <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("SA", burn_iterations = 20, average_iterations = 20),
    start = start
  ))
  expect_equal(fit_capped$sto_fit$burn_iterations, 20L)
  expect_equal(fit_capped$sto_fit$averaged, 20L)
  fit_small <- lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("QN")
  )
  burn <- function(control, start) {
    suppressWarnings(lavaan.pl:::run_sa(
      start,
      fit_small,
      fit_small$lincon,
      control,
      FALSE
    ))
  }
  burn_capped <- burn(lavaanpl_control("SA-QN", burn_iterations = 20), start)
  expect_equal(burn_capped$burn_iterations, 20L)
  expect_true(burn_capped$fisher_computed)
  expect_identical(burn_capped$gain, "fisher")
  expect_equal(sum(burn_capped$path$phase == 3), 0)
})

#### A saddle point is reported, and pmlcfa() returns without standard errors ####
local({
  small <- lavaan.pl:::lavaanpl_data(items[, 1:6])
  model_small <- lavaan.pl:::lavaanpl_model(build_constr_mat(6, 1, "simple"))
  start <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("QN", maxeval = 1)
  ))$init
  start[
    lavaan.pl:::parameter_blocks(model_small, sum(small$cat - 1)) == "lambda"
  ] <- 0
  expect_warning(
    fit_saddle <- lavaan.pl:::fit_lavaanpl(
      small,
      model_small,
      control = lavaanpl_control("SA"),
      start = start
    ),
    "not positive definite"
  )
  expect_false(fit_saddle$sto_fit$converged)
  expect_false(fit_saddle$sto_fit$check$pd)
  expect_null(fit_saddle$vars)
  expect_error(lavaan.pl:::compute_var(fit_saddle), "not positive definite")
  frame <- as.data.frame(lapply(as.data.frame(items[, 1:6]), ordered))
  names(frame) <- paste0("y", 1:6)
  syntax <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"
  template <- lavaan::cfa(
    syntax,
    frame,
    estimator = "PML",
    std.lv = TRUE,
    do.fit = FALSE
  )
  zero_loadings <- replace(
    lavaan::coef(template),
    grepl("=~", names(lavaan::coef(template))),
    0
  )
  expect_warning(
    fit_lavaan <- lavaan.pl::pmlcfa(
      syntax,
      frame,
      std.lv = TRUE,
      start = zero_loadings,
      test = "mean.var.adjusted",
      control = lavaanpl_control("SA")
    ),
    "not positive definite"
  )
  expect_false(lavaan::lavInspect(fit_lavaan, "converged"))
  expect_true(all(
    is.na(lavaan::parameterEstimates(fit_lavaan)$se) |
      lavaan::parameterEstimates(fit_lavaan)$se == 0
  ))
})

#### Default starts have the sign of the data and respect the marker ####
local({
  reversed <- items[, 1:8]
  reversed[, c(2, 5)] <- max(reversed) - reversed[, c(2, 5)]
  data_reversed <- lavaan.pl:::lavaanpl_data(reversed)
  structure_one <- build_constr_mat(8, 1, "simple")
  block <- lavaan.pl:::parameter_blocks(
    lavaan.pl:::lavaanpl_model(structure_one),
    sum(data_reversed$cat - 1)
  )
  start_std <- lavaan.pl:::fit_lavaanpl(
    data_reversed,
    lavaan.pl:::lavaanpl_model(structure_one),
    control = lavaanpl_control("QN")
  )$init
  expect_equal(sign(start_std[block == "lambda"]), c(1, -1, 1, 1, -1, 1, 1, 1))
  model_marker <- lavaan.pl:::lavaanpl_model(
    replace(structure_one, 1, 1),
    psi = matrix(NA)
  )
  block_marker <- lavaan.pl:::parameter_blocks(
    model_marker,
    sum(data_reversed$cat - 1)
  )
  start_marker <- lavaan.pl:::fit_lavaanpl(
    data_reversed,
    model_marker,
    control = lavaanpl_control("QN")
  )$init
  expect_equal(
    sign(start_marker[block_marker == "lambda"]),
    c(-1, 1, 1, -1, 1, 1, 1)
  )
  expect_true(start_marker[block_marker == "logsd"] > log(.25))
  fit_exact <- lavaan.pl:::fit_lavaanpl(
    data_reversed,
    lavaan.pl:::lavaanpl_model(structure_one),
    control = lavaanpl_control("QN")
  )
  fit_stochastic <- lavaan.pl:::fit_lavaanpl(
    data_reversed,
    lavaan.pl:::lavaanpl_model(structure_one),
    control = lavaanpl_control("SA")
  )
  expect_true(fit_stochastic$sto_fit$converged)
  expect_equal(
    sign(fit_stochastic$parameter_vector[block == "lambda"]),
    sign(fit_exact$parameter_vector[block == "lambda"])
  )
})

#### A distance explained by the noise warns and converges, one it does not explain fails ####
local({
  structure_many <- build_constr_mat(p, q, "simple")
  misfit <- items
  set.seed(14)
  misfit[, 1:10] <- pmin(
    pmax(misfit[, 1:10] + sample(-1:1, 10 * n, TRUE, c(.15, .7, .15)), 0),
    3
  )
  misfit[, 21:30] <- pmin(pmax(misfit[, 21:30] + misfit[, 1:10] - 1, 0), 3)
  data_misfit <- lavaan.pl:::lavaanpl_data(misfit)
  fits <- lapply(1:6, function(seed) {
    suppressWarnings(lavaan.pl:::fit_lavaanpl(
      data_misfit,
      lavaan.pl:::lavaanpl_model(structure_many),
      control = lavaanpl_control("SA", seed = seed, average_iterations = 100)
    ))
  })
  for (fit in fits) {
    expect_identical(
      fit$sto_fit$converged,
      fit$sto_fit$skipped_averaging == 0 &&
        isTRUE(fit$sto_fit$check$pd) &&
        !(fit$sto_fit$check$z_max > fit$sto_fit$check$z_crit &&
          fit$sto_fit$check$distance > 1e-2)
    )
  }
  noisy <- fits[[which.max(vapply(
    fits,
    function(x) if (x$sto_fit$converged) x$sto_fit$check$distance else 0,
    numeric(1)
  ))]]
  expect_true(noisy$sto_fit$check$distance > 1)
  expect_true(noisy$sto_fit$converged)
  expect_warning(
    lavaan.pl:::fit_lavaanpl(
      data_misfit,
      lavaan.pl:::lavaanpl_model(structure_many),
      control = noisy$control
    ),
    "account for"
  )
  small <- lavaan.pl:::lavaanpl_data(items[, 1:8])
  model_small <- lavaan.pl:::lavaanpl_model(build_constr_mat(8, 1, "simple"))
  far <- lavaan.pl:::fit_lavaanpl(
    small,
    model_small,
    control = lavaanpl_control("QN")
  )$parameter_vector
  thresholds <- lavaan.pl:::parameter_blocks(model_small, sum(small$cat - 1)) ==
    "tau"
  far[thresholds] <- far[thresholds] + .3
  expect_warning(
    fit_far <- lavaan.pl:::fit_lavaanpl(
      small,
      model_small,
      control = lavaanpl_control(
        "SA",
        alpha = 1e-4,
        burn_iterations = 5,
        average_iterations = 5
      ),
      start = far
    ),
    "more than the optimisation noise explains"
  )
  expect_false(fit_far$sto_fit$converged)
})

#### SA-QN starts the exact optimiser from the burn-in and its curvature ####
local({
  fit_saqn <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA-QN")
  )
  expect_identical(fit_saqn$method, "SA-QN")
  expect_equal(
    fit_saqn$parameter_vector,
    fit_pml$parameter_vector,
    tolerance = 1e-4
  )
  expect_equal(
    lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA-QN", seed = 7)
    )$parameter_vector,
    fit_saqn$parameter_vector,
    tolerance = 1e-4
  )
  expect_null(lavaan.pl:::compute_var(fit_saqn)$noise)
  expect_null(fit_saqn$sto_fit$invh)
  burn <- lavaan.pl:::run_sa(
    fit_saqn$init,
    fit_saqn,
    fit_saqn$lincon,
    lavaanpl_control("SA-QN"),
    FALSE
  )
  expect_equal(dim(burn$invh), rep(length(fit_saqn$parameter_vector), 2))
  expect_equal(
    burn$burn_iterations,
    8L * as.integer(ceiling(1 / burn$eta0))
  )
  fit_flat <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("QN"),
    start = burn$parameter_vector
  )
  expect_true(
    fit_saqn$num_fit$info[["neval"]] < fit_flat$num_fit$info[["neval"]]
  )
  expect_equal(
    length(
      lavaan.pl:::run_sa(
        fit_saqn$init,
        fit_saqn,
        fit_saqn$lincon,
        lavaanpl_control("SA", average_iterations = 20),
        FALSE
      )$invh
    ),
    0
  )
})

#### SA-QN can start the exact optimiser from the burn-in gain instead of the full Fisher inverse ####
local({
  gain <- lavaanpl_control("SA-QN", full_fisher = FALSE)
  fit_gain <- lavaan.pl:::fit_lavaanpl(data, model, control = gain)
  expect_false(fit_gain$sto_fit$fisher_computed)
  expect_false(identical(fit_gain$sto_fit$gain, "fisher"))
  expect_true(fit_gain$num_fit$converged)
  expect_equal(
    fit_gain$parameter_vector,
    fit_pml$parameter_vector,
    tolerance = 1e-4
  )
  burn <- lavaan.pl:::run_sa(
    fit_gain$init,
    fit_gain,
    fit_gain$lincon,
    gain,
    FALSE
  )
  expect_equal(dim(burn$invh), rep(length(fit_gain$lincon$free_idx), 2))
  expect_true(isSymmetric(burn$invh))
  expect_silent(chol(burn$invh))
})

#### SA-QN starts the exact optimiser from the starting values when the burn-in does not improve on them ####
local({
  fit_opt <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA-QN", burn_iterations = 40),
    start = fit_pml$parameter_vector
  )
  expect_equal(fit_opt$num_fit$path$parameter_vector[[1]], fit_opt$init)
  expect_true(fit_opt$num_fit$converged)
  expect_equal(
    fit_opt$parameter_vector,
    fit_pml$parameter_vector,
    tolerance = 1e-4
  )
})

#### Several SA-QN starts keep the highest pairwise log-likelihood of the runs with those seeds ####
local({
  logl <- function(fit)
    lavaan.pl:::cpp_pl(
      fit$parameter_vector,
      fit$model$models,
      fit$cpp_inputs
    )$pl
  runs <- lapply(
    5:7,
    function(seed)
      lavaan.pl:::fit_lavaanpl(
        data,
        model,
        control = lavaanpl_control("SA-QN", seed = seed)
      )
  )
  fit_three <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA-QN", seed = 5, nstarts = 3)
  )
  expect_equal(fit_three$sto_fit$logl_by_start, vapply(runs, logl, numeric(1)))
  expect_equal(logl(fit_three), max(vapply(runs, logl, numeric(1))))
  expect_equal(
    fit_three$parameter_vector,
    runs[[which.min(vapply(
      runs,
      function(r) r$num_fit$value,
      numeric(1)
    ))]]$parameter_vector
  )
  expect_identical(length(runs[[1]]$sto_fit$logl_by_start), 1L)
})

#### SA needs the averaged phase, whose noise enters the variance ####
local({
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", average_iterations = 0)
    ),
    "average_iterations"
  )
})

#### Fixed-loading (Rasch) models count item-level parameter support p - 1 ####
local({
  rasch_dat <- as.data.frame(LSAT)
  fit_rasch_sa <- pmlcfa(
    "f =~ 1*y1 + 1*y2 + 1*y3 + 1*y4 + 1*y5",
    rasch_dat,
    std.lv = FALSE,
    control = lavaanpl_control("SA")
  )
  int_rasch <- get_lavaanpl_internal(fit_rasch_sa)
  expect_identical(int_rasch$sto_fit$min_support, 4L)
  expect_true(int_rasch$sto_fit$converged)
})

#### SA invariants from sa-note.qmd: 3 phases, compact diagonal, doubling, full-pair check, threads, update ####
local({
  st <- fit_sa$sto_fit
  w <- as.integer(ceiling(1 / st$eta0))
  expect_equal(
    st$eta0,
    0.2 * min(1, st$pairs_per_iteration * st$min_support / data$pairs),
    tolerance = 1e-12
  )
  expect_identical(st$warmup_iterations, 4L * w)
  expect_identical(st$sqn_iterations, 4L * w)
  expect_identical(st$burn_iterations, 8L * w)
  expect_true(st$sqn_accepted + st$sqn_skipped <= 4L)
  expect_true(all(c(0L, 1L, 2L, 3L) %in% st$path$phase))

  # Batch-means power-of-two sizing
  bm <- st$batch_means
  expect_true(bm$stopped)
  expect_true(st$averaged >= 16L * w)
  mult <- bm$batch_size / (4L * w)
  expect_true(mult >= 1 && abs(log2(mult) - round(log2(mult))) < 1e-12)

  # Compact L-BFGS diagonal matches dense inverse diagonal exactly (std.lv = TRUE and marker)
  burn_nf <- lavaan.pl:::run_sa(
    fit_sa$init,
    fit_sa,
    fit_sa$lincon,
    lavaanpl_control("SA-QN", full_fisher = FALSE),
    FALSE
  )
  expect_equal(
    burn_nf$naive_se,
    sqrt(diag(burn_nf$invh) / data$n),
    tolerance = 1e-10
  )

  # FIFO eviction with small sqn_memory and long burn_iterations
  burn_evict <- lavaan.pl:::run_sa(
    fit_sa$init,
    fit_sa,
    fit_sa$lincon,
    lavaanpl_control("SA-QN", burn_iterations = 20L * w, sqn_memory = 2L, full_fisher = FALSE),
    FALSE
  )
  expect_true(burn_evict$sqn_pairs <= 2L)
  expect_true(burn_evict$sqn_accepted > 2L)

  # Multi-threaded SA matches single-threaded SA deterministically
  fit_sa_2c <- lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("SA"),
    ncores = 2
  )
  expect_equal(fit_sa_2c$parameter_vector, fit_sa$parameter_vector, tolerance = 1e-12)

  # Full-pair SA (LSAT) biased check warns cleanly without contradictory z vs threshold
  lsat_tpl <- lavaan::cfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE, estimator = "PML", do.fit = FALSE)
  lsat_bad <- lavaan::coef(lsat_tpl)
  lsat_bad[grepl("\\|", names(lsat_bad))] <- lsat_bad[grepl("\\|", names(lsat_bad))] + 0.25
  expect_warning(
    fit_lsat_bad <- pmlcfa(
      "eta =~ y1 + y2 + y3 + y4 + y5",
      LSAT,
      std.lv = TRUE,
      test = "none",
      start = lsat_bad,
      control = lavaanpl_control("SA", alpha = 1e-4, burn_iterations = 4, average_iterations = 4)
    ),
    "pair-sampling noise"
  )
  expect_false(lavaan::lavInspect(fit_lsat_bad, "converged"))

  # SA with computevar_numderiv = TRUE and update()
  fit_lsat_nd <- pmlcfa(
    "eta =~ y1 + y2 + y3 + y4 + y5",
    LSAT,
    std.lv = TRUE,
    estimator.args = list(ncores = 1, computevar_numderiv = TRUE),
    control = lavaanpl_control("SA")
  )
  expect_true(lavaan::lavInspect(fit_lsat_nd, "converged"))
  fit_lsat_upd <- stats::update(
    fit_lsat_nd,
    control = lavaanpl_control("SA", decay = 0.7)
  )
  expect_true(lavaan::lavInspect(fit_lsat_upd, "converged"))
})
