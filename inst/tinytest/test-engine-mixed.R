source("fixtures/helpers.R", local = TRUE)

sim_mixed <- function(n = 800, p = 6, seed = 1) {
  set.seed(seed)
  covariates <- cbind(rbinom(n, 1, .5), rnorm(n))
  eta <- as.vector(covariates %*% c(.5, -.3)) + rnorm(n)
  latent <- sapply(seq_len(p), function(j) .7 * eta + rnorm(n, 0, sqrt(.51)))
  numeric_items <- c(TRUE, TRUE, rep(FALSE, p - 2L))
  responses <- latent
  responses[, 1] <- 10 * latent[, 1] + 3
  responses[, 2] <- 0.1 * latent[, 2] - 1
  for (j in 3:p) responses[, j] <- findInterval(latent[, j], c(-.8, 0, .8))
  frame <- as.data.frame(responses)
  names(frame) <- paste0("y", seq_len(p))
  for (j in 3:p) frame[[j]] <- ordered(frame[[j]])
  frame$x1 <- covariates[, 1]
  frame$x2 <- covariates[, 2]
  list(
    responses = responses,
    covariates = covariates,
    numeric_items = numeric_items,
    frame = frame
  )
}

#### Mixed items fit, rescaling invariance, validation, and just-identified mediation ####
local({
  n_sm <- 300
  p <- 6
  sim <- sim_mixed(n = n_sm, p = p, seed = 1)
  loadings_structure <- matrix(NA, p, 1)
  data_mixed <- lavaan.pl:::lavaanpl_data(
    sim$responses,
    numeric = sim$numeric_items
  )
  model_mixed <- lavaan.pl:::lavaanpl_model(
    loadings_structure,
    numeric = sim$numeric_items
  )
  fit_mixed <- lavaan.pl:::fit_lavaanpl(
    data_mixed,
    model_mixed,
    control = lavaanpl_control("QN")
  )

  expect_equal(data_mixed$cat[1:2], c(1, 1), check.attributes = FALSE)
  expect_equal(fit_mixed$dims$tau, 12)
  expect_equal(fit_mixed$dims$nu, 2)
  expect_equal(fit_mixed$dims$scale, 2)
  expect_equal(
    lavaan.pl:::parameter_names(data_mixed, model_mixed)[c(19, 20, 21, 22)],
    c("nu[1]", "nu[2]", "logrsd[1]", "logrsd[2]")
  )
  expect_equal(length(data_mixed$freq[[1]]), 6 * 16)
  par <- lavaan.pl:::vector_to_matrices(
    fit_mixed$model,
    fit_mixed$parameter_vector,
    fit_mixed$data$nthr
  )[[1]]
  expect_equal(diag(par$theta)[3:p], rep(0, 4))
  expect_true(all(diag(par$theta)[1:2] > 0))
  expect_equal(par$delta, rep(1, p))

  rescaled <- sim$responses
  rescaled[, 1] <- 100 * rescaled[, 1] + 7
  fit_rescaled <- lavaan.pl:::fit_lavaanpl(
    lavaan.pl:::lavaanpl_data(rescaled, numeric = sim$numeric_items),
    model_mixed,
    control = lavaanpl_control("QN")
  )
  par_rescaled <- lavaan.pl:::vector_to_matrices(
    fit_rescaled$model,
    fit_rescaled$parameter_vector,
    fit_rescaled$data$nthr
  )[[1]]
  expect_equal(par_rescaled$lambda[1], 100 * par$lambda[1], tolerance = 1e-3)
  expect_equal(par_rescaled$lambda[-1], par$lambda[-1], tolerance = 1e-3)
  expect_equal(par_rescaled$nu[1], 100 * par$nu[1] + 7, tolerance = 1e-3)
  expect_equal(
    pl_val(fit_rescaled),
    pl_val(fit_mixed) - n_sm * (p - 1) * log(100),
    tolerance = 1e-6
  )

  expect_error(
    lavaan.pl:::lavaanpl_data(
      sim$responses,
      numeric = sim$numeric_items,
      missing = "available.cases"
    ),
    "available\\.cases"
  )
  expect_error(lavaan.pl:::lavaanpl_data(
    sim$responses,
    numeric = c(TRUE, FALSE)
  ))
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      data_mixed,
      lavaan.pl:::lavaanpl_model(loadings_structure),
      control = lavaanpl_control("QN")
    ),
    "same numeric items"
  )
  expect_error(
    pmlsem(
      "f =~ y1 + y2 + y3 + y4 + y5 + y6\nf ~ x1",
      sim$frame,
      ordered = FALSE,
      missing = "available.cases",
      do.fit = FALSE
    ),
    "available\\.cases",
    class = "lavaanpl_invalid_data"
  )

  set.seed(11)
  x <- rnorm(300)
  m <- 0.5 * x + rnorm(300)
  med_df <- data.frame(x, m, y = 0.7 * m + rnorm(300))
  med_mod <- "y ~ c*x\nm ~ a*x\ny ~ b*m\nab := a*b"
  expect_equal(
    coef(pmlsem(
      med_mod,
      med_df,
      ordered = FALSE,
      samplestats = FALSE,
      se = "none",
      test = "none"
    )),
    coef(lavaan::sem(med_mod, med_df, conditional.x = TRUE)),
    tolerance = 1e-4
  )
})

#### Mixed-item recovery, tables vs units, lavaan check, PLRT, SA, and multi-threading ####
if (at_home()) {
  n <- 800
  p <- 6
  sim <- sim_mixed(n = n, p = p, seed = 1)
  responses <- sim$responses
  covariates <- sim$covariates
  numeric_items <- sim$numeric_items
  frame <- sim$frame
  loadings_structure <- matrix(NA, p, 1)
  syntax <- "f =~ y1 + y2 + y3 + y4 + y5 + y6"

  data_mixed <- lavaan.pl:::lavaanpl_data(responses, numeric = numeric_items)
  model_mixed <- lavaan.pl:::lavaanpl_model(
    loadings_structure,
    numeric = numeric_items
  )
  fit_mixed <- lavaan.pl:::fit_lavaanpl(
    data_mixed,
    model_mixed,
    control = lavaanpl_control("QN")
  )
  data_both <- lavaan.pl:::lavaanpl_data(
    responses,
    numeric = numeric_items,
    x = covariates
  )
  model_both <- lavaan.pl:::lavaanpl_model(
    loadings_structure,
    gamma = matrix(NA, 1, 2),
    numeric = numeric_items
  )
  fit_both <- lavaan.pl:::fit_lavaanpl(
    data_both,
    model_both,
    control = lavaanpl_control("QN")
  )

  local({
    par <- lavaan.pl:::vector_to_matrices(
      fit_mixed$model,
      fit_mixed$parameter_vector,
      fit_mixed$data$nthr
    )[[1]]
    total <- par$lambda^2 + c(diag(par$theta)[1:2], 1, 1, 1, 1)
    expect_equal(par$nu[1:2], colMeans(responses[, 1:2]), tolerance = .03)
    expect_equal(
      sqrt(total[1:2]),
      apply(responses[, 1:2], 2, sd),
      tolerance = .03
    )
    par_both <- lavaan.pl:::vector_to_matrices(
      fit_both$model,
      fit_both$parameter_vector,
      fit_both$data$nthr
    )[[1]]
    se <- lavaan.pl:::compute_var(fit_both)$se
    gamma <- as.vector(par_both$gamma)
    expect_true(all(abs(gamma / tail(se, 2)) > 3))
    expect_equal(sign(gamma), sign(c(.5, -.3)))
  })

  local({
    set.seed(5)
    n_tab <- 200
    discrete <- cbind(rbinom(n_tab, 1, .5), rbinom(n_tab, 1, .3))
    data_discrete <- lavaan.pl:::lavaanpl_data(
      responses[seq_len(n_tab), ],
      numeric = numeric_items,
      x = discrete
    )
    expect_true(data_discrete$tables)
    model_discrete <- lavaan.pl:::lavaanpl_model(
      loadings_structure,
      gamma = matrix(NA, 1, 2),
      numeric = numeric_items
    )
    theta <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
      data_discrete,
      model_discrete,
      control = lavaanpl_control("QN", maxeval = 1)
    ))$init +
      0.02
    models <- list(model_discrete)
    inputs <- lavaan.pl:::cpp_inputs(data_discrete)
    with_tables <- force_tables(inputs, TRUE)
    with_units <- force_tables(inputs, FALSE)
    pl_tables <- lavaan.pl:::cpp_pl(theta, models, with_tables, 1L)
    pl_units <- lavaan.pl:::cpp_pl(theta, models, with_units, 1L)
    hj_tables <- lavaan.pl:::cpp_sandwich(theta, models, with_tables, TRUE)
    hj_units <- lavaan.pl:::cpp_sandwich(theta, models, with_units, TRUE)
    expect_equal(pl_units$pl, pl_tables$pl, tolerance = 1e-10)
    expect_equal(pl_units$gradient, pl_tables$gradient, tolerance = 1e-8)
    expect_equal(hj_units$H, hj_tables$H, tolerance = 1e-8)
    expect_equal(hj_units$J, hj_tables$J, tolerance = 1e-8)
    expect_equal(hj_units$pairvar, hj_tables$pairvar, tolerance = 1e-8)
  })

  local({
    fit <- pmlsem(
      paste(syntax, "f ~ x1 + x2", sep = "\n"),
      frame,
      std.lv = TRUE,
      ordered = FALSE,
      control = lavaanpl_control("QN")
    )
    engine_fit <- get_lavaanpl_internal(fit)
    lavaan_logl <- function(x) {
      table <- lavaan::parTable(x)
      table$start <- table$est
      lavTech(
        lavaan::lavaan(table, frame, estimator = "PML", do.fit = FALSE),
        "optim"
      )$logl
    }
    expect_true(lavInspect(fit, "converged"))
    expect_equal(as.numeric(logLik(fit)), lavaan_logl(fit), tolerance = 1e-7)
    gradient <- lavaan.pl:::cpp_pl(
      engine_fit$parameter_vector,
      engine_fit$model$models,
      engine_fit$cpp_inputs,
      1L
    )$gradient
    expect_true(max(abs(gradient)) / n < 1e-4)

    fit_direct <- pmlsem(
      paste(syntax, "f ~ x1\ny1 ~ x2\ny3 ~ x2", sep = "\n"),
      frame,
      std.lv = TRUE,
      ordered = FALSE
    )
    expect_equal(get_lavaanpl_internal(fit_direct, "dims")$kappa, 2)
    expect_equal(
      as.numeric(logLik(fit_direct)),
      lavaan_logl(fit_direct),
      tolerance = 1e-7
    )
    expect_true(is.finite(coef(fit_direct)["y1~x2"]))
  })

  local({
    test <- lavaan.pl:::compute_plrt(
      fit_both,
      lavaan.pl:::compute_var(fit_both)
    )
    expect_equal(
      test$model$df,
      12 + 2 * p + 2 * 2 + p * (p - 1) / 2 - fit_both$dims$npar
    )
    expect_equal(test$baseline$df, p * (p - 1) / 2)
    expect_true(is.finite(test$model$stat.scaled))
    expect_true(is.finite(test$baseline$stat.scaled))
    fit_nested <- lavaan.pl:::fit_lavaanpl(
      data_both,
      lavaan.pl:::lavaanpl_model(
        loadings_structure,
        gamma = matrix(c(NA, 0), 1, 2),
        numeric = numeric_items
      ),
      control = lavaanpl_control("QN")
    )
    difference <- lavaan.pl:::compute_plrt(fit_nested, h1 = fit_both)$model
    expect_equal(difference$df, 1)
    expect_true(difference$pvalue.scaled < .05)
  })

  local({
    fit_sa <- lavaan.pl:::fit_lavaanpl(
      fit_both$data,
      fit_both$model,
      control = lavaanpl_control("SA", pairs_per_iteration = 4)
    )
    expect_true(fit_sa$sto_fit$converged)
    expect_true(distance_in_se(fit_sa, fit_both) < 1)
    expect_true(all(lavaan.pl:::compute_var(fit_sa)$optimisation_noise >= 0))
  })

  local({
    serial_res <- lavaan.pl:::with_rcpp_threads(1L, {
      list(
        hj = lavaan.pl:::cpp_sandwich(
          fit_both$parameter_vector,
          fit_both$model$models,
          fit_both$cpp_inputs,
          TRUE
        ),
        pl = lavaan.pl:::cpp_pl(
          fit_both$parameter_vector,
          fit_both$model$models,
          fit_both$cpp_inputs,
          1L
        )
      )
    })
    serial_test <- lavaan.pl:::compute_plrt(
      fit_both,
      lavaan.pl:::compute_var(fit_both)
    )
    par_res <- lavaan.pl:::with_rcpp_threads(4L, {
      list(
        hj = lavaan.pl:::cpp_sandwich(
          fit_both$parameter_vector,
          fit_both$model$models,
          fit_both$cpp_inputs,
          TRUE
        ),
        pl = lavaan.pl:::cpp_pl(
          fit_both$parameter_vector,
          fit_both$model$models,
          fit_both$cpp_inputs,
          1L
        )
      )
    })
    expect_equal(par_res$pl$pl, serial_res$pl$pl, tolerance = 1e-12)
    expect_equal(par_res$pl$gradient, serial_res$pl$gradient, tolerance = 1e-8)
    expect_equal(par_res$hj$H, serial_res$hj$H, tolerance = 1e-10)
    expect_equal(par_res$hj$J, serial_res$hj$J, tolerance = 1e-10)
    expect_equal(par_res$hj$pairvar, serial_res$hj$pairvar, tolerance = 1e-10)
    threaded <- fit_both
    threaded$cores <- 4
    parallel_test <- lavaan.pl:::compute_plrt(
      threaded,
      lavaan.pl:::compute_var(threaded)
    )
    expect_equal(
      parallel_test$model$stat.scaled,
      serial_test$model$stat.scaled,
      tolerance = 1e-8
    )
  })
}
