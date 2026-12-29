source("fixtures/helpers.R", local = TRUE)

sim_mimic <- function(n, p, covariates, gamma, seed = 2) {
  set.seed(seed)
  eta <- as.vector(covariates %*% gamma) + rnorm(n)
  items <- sapply(seq_len(p), function(j) {
    findInterval(.7 * eta + rnorm(n, 0, sqrt(.51)), c(-.8, 0, .8))
  })
  storage.mode(items) <- "double"
  items
}

#### Covariate strata, use_tables() crossover, validation, and MIMIC pmlsem() ####
local({
  n_sm <- 250
  p <- 6
  set.seed(1)
  binary_sm <- cbind(rbinom(n_sm, 1, .5), rbinom(n_sm, 1, .3))
  items_sm <- sim_mimic(n_sm, p, binary_sm, c(.5, -.3), seed = 2)
  loadings_sm <- matrix(NA, p, 1)
  markers_sm <- replace(loadings_sm, 1, 1)
  data_sm <- lavaan.pl:::lavaanpl_data(items_sm, x = binary_sm)
  model_sm <- lavaan.pl:::lavaanpl_model(
    markers_sm,
    psi = matrix(NA),
    gamma = matrix(NA, 1, 2)
  )
  fit_sm <- lavaan.pl:::fit_lavaanpl(
    data_sm,
    model_sm,
    control = lavaanpl_control("QN")
  )

  expect_equal(nrow(data_sm$strata[[1]]), 4)
  expect_equal(
    length(data_sm$freq[[1]]),
    4 * length(lavaan.pl:::cpp_pairs_freq(items_sm, data_sm$cat))
  )
  expect_equal(sum(data_sm$freq[[1]]), n_sm * p * (p - 1) / 2)
  expect_equal(
    data_sm$strata[[1]][data_sm$stratum + 1, , drop = FALSE],
    binary_sm,
    check.attributes = FALSE
  )
  first <- data_sm$stratum == 0
  expect_equal(
    data_sm$freq[[1]][seq_along(lavaan.pl:::cpp_pairs_freq(
      items_sm,
      data_sm$cat
    ))],
    lavaan.pl:::cpp_pairs_freq(items_sm[first, ], data_sm$cat)
  )
  expect_equal(ncol(fit_sm$data$X), 2)
  expect_equal(fit_sm$dims$gamma, 2)
  expect_equal(
    tail(lavaan.pl:::parameter_names(data_sm, model_sm), 2),
    c("gamma[1,1]", "gamma[1,2]")
  )

  expect_error(lavaan.pl:::lavaanpl_data(items_sm, x = binary_sm[1:10, ]))
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items_sm),
      lavaan.pl:::lavaanpl_model(loadings_sm, gamma = matrix(NA, 1, 2)),
      control = lavaanpl_control("QN")
    ),
    "one column per covariate"
  )
  expect_error(lavaan.pl:::lavaanpl_model(
    loadings_sm,
    gamma = matrix(NA, 2, 2)
  ))

  mimic_df <- as.data.frame(items_sm)
  names(mimic_df) <- paste0("y", 1:p)
  for (item in names(mimic_df)) mimic_df[[item]] <- ordered(mimic_df[[item]])
  mimic_df$x1 <- binary_sm[, 1]
  mimic_df$x2 <- binary_sm[, 2]
  syntax <- "f =~ y1 + y2 + y3 + y4 + y5 + y6\nf ~ x1 + x2"
  fit_sem <- pmlsem(
    syntax,
    mimic_df,
    samplestats = FALSE,
    se = "none",
    test = "none"
  )
  expect_true(lavInspect(fit_sem, "converged"))
  expect_equal(get_lavaanpl_internal(fit_sem, "dims")$gamma, 2L)
  expect_equal(
    unname(coef(fit_sem)[c("f~x1", "f~x2")]),
    as.vector(
      lavaan.pl:::vector_to_matrices(
        fit_sm$model,
        fit_sm$parameter_vector,
        fit_sm$data$nthr
      )[[1]]$gamma
    ),
    tolerance = 1e-3
  )

  use_tables <- lavaan.pl:::use_tables
  corners <- function(y, categories) {
    pairs <- combn(ncol(y), 2)
    sum(apply(pairs, 2, function(pair) {
      k <- pair[1]
      l <- pair[2]
      sum(mapply(
        function(a, b) {
          if (is.na(a) || is.na(b)) return(0)
          length(intersect(c(a, a + 1), seq_len(categories[k] - 1))) *
            length(intersect(c(b, b + 1), seq_len(categories[l] - 1)))
        },
        y[, k],
        y[, l]
      ))
    }))
  }
  set.seed(31)
  categories <- c(5, 3, 2, 4)
  y <- sapply(categories, function(m) sample(0:(m - 1), 200, TRUE))
  y[sample(length(y), 40)] <- NA
  a <- 2 - (y == 0) - sweep(y, 2, categories - 1, "==")
  a[is.na(a)] <- 0
  observations <- corners(y, categories)
  expect_equal(sum((rowSums(a)^2 - rowSums(a^2)) / 2), observations)
  grid <- sum(combn(categories - 1, 2, prod))
  crossover <- observations / grid
  stratum <- seq_len(nrow(y))
  expect_true(use_tables(floor(crossover) - 1, y, categories, stratum))
  expect_false(use_tables(ceiling(crossover) + 1, y, categories, stratum))
  expect_true(use_tables(1, y, categories, rep(0, nrow(y))))
  binary_3 <- sapply(1:3, function(j) rep(0:1, 100))
  expect_true(use_tables(50, binary_3, rep(2, 3), 1:200))
  expect_false(use_tables(2, binary_3, rep(2, 3), rep(0:1, 100)))
  expect_false(use_tables(200, binary_3, rep(2, 3), 1:200))
  expect_true(use_tables(
    10,
    cbind(rnorm(200), binary_3[, 1]),
    c(1, 2),
    rep(0:9, 20)
  ))
})

#### Multigroup equivalence, tables vs units, continuous covariates, PLRT, invariance, and SA ####
if (at_home()) {
  n <- 1500
  p <- 6
  set.seed(1)
  binary <- cbind(rbinom(n, 1, .5), rbinom(n, 1, .3))
  items <- sim_mimic(n, p, binary, c(.5, -.3), seed = 2)
  loadings_structure <- matrix(NA, p, 1)
  loadings_markers <- replace(loadings_structure, 1, 1)
  data <- lavaan.pl:::lavaanpl_data(items, x = binary)
  model <- lavaan.pl:::lavaanpl_model(
    loadings_markers,
    psi = matrix(NA),
    gamma = matrix(NA, 1, 2)
  )
  fit <- lavaan.pl:::fit_lavaanpl(data, model, control = lavaanpl_control("QN"))

  local({
    key <- paste(binary[, 1], binary[, 2])
    patterns <- c("0 0", "1 0", "0 1", "1 1")
    ordering <- order(match(key, patterns))
    data_groups <- lavaan.pl:::lavaanpl_data(
      items[ordering, ],
      group = key[ordering]
    )
    groups <- lavaan.pl:::lavaanpl_groups(list(
      lavaan.pl:::lavaanpl_model(loadings_markers, psi = matrix(NA), alpha = 0),
      lavaan.pl:::lavaanpl_model(
        loadings_markers,
        psi = matrix(NA),
        alpha = NA
      ),
      lavaan.pl:::lavaanpl_model(
        loadings_markers,
        psi = matrix(NA),
        alpha = NA
      ),
      lavaan.pl:::lavaanpl_model(loadings_markers, psi = matrix(NA), alpha = NA)
    ))
    names_groups <- lavaan.pl:::parameter_names(data_groups, groups)
    shared <- names_groups[!grepl("\\.g|^alpha", names_groups)]
    constraint <- function(names, values) {
      replace(numeric(length(names_groups)), match(names, names_groups), values)
    }
    equalities <- do.call(
      rbind,
      lapply(2:4, function(g) {
        t(sapply(shared, function(x) {
          constraint(c(x, paste0(x, ".g", g)), c(1, -1))
        }))
      })
    )
    additive <- constraint(
      c("alpha[1].g4", "alpha[1].g2", "alpha[1].g3"),
      c(1, -1, -1)
    )
    groups$constraints <- list(
      A = unname(rbind(equalities, additive)),
      b = numeric(nrow(equalities) + 1)
    )
    fit_groups <- lavaan.pl:::fit_lavaanpl(
      data_groups,
      groups,
      control = lavaanpl_control("QN")
    )
    par_groups <- lavaan.pl:::vector_to_matrices(
      groups,
      fit_groups$parameter_vector,
      data_groups$nthr
    )
    par <- lavaan.pl:::vector_to_matrices(
      fit$model,
      fit$parameter_vector,
      fit$data$nthr
    )[[1]]
    expect_equal(par$tau, par_groups[[1]]$tau, tolerance = 1e-4)
    expect_equal(par$lambda, par_groups[[1]]$lambda, tolerance = 1e-4)
    expect_equal(par$psi, par_groups[[1]]$psi, tolerance = 1e-4)
    expect_equal(
      as.vector(par$gamma),
      c(par_groups[[2]]$alpha, par_groups[[3]]$alpha),
      tolerance = 1e-4
    )
    expect_equal(pl_val(fit), pl_val(fit_groups), tolerance = 1e-8)
  })

  local({
    plain <- lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items),
      lavaan.pl:::lavaanpl_model(loadings_structure),
      control = lavaanpl_control("QN")
    )
    ignored <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(loadings_structure),
      control = lavaanpl_control("QN")
    )
    expect_equal(
      ignored$parameter_vector,
      plain$parameter_vector,
      tolerance = 1e-5
    )

    gamma <- as.vector(
      lavaan.pl:::vector_to_matrices(
        fit$model,
        fit$parameter_vector,
        fit$data$nthr
      )[[1]]$gamma
    )
    se <- lavaan.pl:::compute_var(fit)$se
    expect_true(all(
      abs(
        tail(
          lavaan.pl:::transform_parameters(
            fit$model,
            fit$parameter_vector,
            fit$data$nthr
          ),
          2
        ) -
          gamma
      ) <
        1e-12
    ))
    expect_true(all(gamma / tail(se, 2) * sign(c(.5, -.3)) > 3))

    shifted <- items
    shifted[, 1] <- pmin(pmax(shifted[, 1] + binary[, 2], 0), 3)
    kappa <- matrix(0, p, 2)
    kappa[1, 2] <- NA
    fit_direct <- lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(shifted, x = binary),
      lavaan.pl:::lavaanpl_model(
        loadings_markers,
        psi = matrix(NA),
        gamma = matrix(NA, 1, 2),
        kappa = kappa
      ),
      control = lavaanpl_control("QN")
    )
    par_d <- lavaan.pl:::vector_to_matrices(
      fit_direct$model,
      fit_direct$parameter_vector,
      fit_direct$data$nthr
    )[[1]]
    expect_true(par_d$kappa[1, 2] > .5)
    expect_equal(sum(par_d$kappa != 0), 1)

    with_missing <- binary
    with_missing[1:20, 1] <- NA
    expect_message(
      data_missing <- lavaan.pl:::lavaanpl_data(items, x = with_missing),
      "20 observations"
    )
    expect_equal(data_missing$n, n - 20)
    expect_equal(
      data_missing$freq,
      lavaan.pl:::lavaanpl_data(items[-(1:20), ], x = binary[-(1:20), ])$freq
    )

    times <- rep(1:3, length.out = n)
    rows <- rep(seq_len(n), times)
    data_replicated <- lavaan.pl:::lavaanpl_data(
      items[rows, ],
      x = binary[rows, ]
    )
    data_weighted <- lavaan.pl:::lavaanpl_data(
      items,
      x = binary,
      weights = times,
      weights_type = "frequency"
    )
    scale_w <- mean(times)
    expect_equal(data_weighted$freq[[1]] * scale_w, data_replicated$freq[[1]])
    theta_w <- fit$parameter_vector + 0.05
    pl_w <- lavaan.pl:::cpp_pl(
      theta_w,
      list(model),
      lavaan.pl:::cpp_inputs(data_weighted),
      1L
    )
    pl_r <- lavaan.pl:::cpp_pl(
      theta_w,
      list(model),
      lavaan.pl:::cpp_inputs(data_replicated),
      1L
    )
    expect_equal(pl_w$pl * scale_w, pl_r$pl)
    expect_equal(pl_w$gradient * scale_w, pl_r$gradient)
    hj_w <- lavaan.pl:::cpp_sandwich(
      theta_w,
      list(model),
      lavaan.pl:::cpp_inputs(data_weighted)
    )
    hj_r <- lavaan.pl:::cpp_sandwich(
      theta_w,
      list(model),
      lavaan.pl:::cpp_inputs(data_replicated)
    )
    expect_equal(hj_w$H, hj_r$H)
    expect_equal(hj_w$J, hj_r$J)

    fit_sa <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", pairs_per_iteration = 4)
    )
    expect_true(fit_sa$sto_fit$converged)
    expect_true(distance_in_se(fit_sa, fit) < 1)
    expect_true(all(lavaan.pl:::compute_var(fit_sa)$optimisation_noise >= 0))
  })

  local({
    n_tab <- 250
    items_tab <- items[seq_len(n_tab), ]
    binary_tab <- binary[seq_len(n_tab), ]
    simulated_missing <- items_tab
    set.seed(9)
    simulated_missing[sample(length(items_tab), 50)] <- NA
    gamma <- matrix(NA, 1, 2)
    kappa <- matrix(0, p, 2)
    kappa[2, 1] <- NA
    cases <- list(
      plain = list(
        data = lavaan.pl:::lavaanpl_data(items_tab),
        model = lavaan.pl:::lavaanpl_model(loadings_structure)
      ),
      gamma_kappa = list(
        data = lavaan.pl:::lavaanpl_data(items_tab, x = binary_tab),
        model = lavaan.pl:::lavaanpl_model(
          loadings_structure,
          gamma = gamma,
          kappa = kappa
        )
      ),
      available = list(
        data = lavaan.pl:::lavaanpl_data(
          simulated_missing,
          missing = "available.cases",
          x = binary_tab
        ),
        model = lavaan.pl:::lavaanpl_model(
          loadings_markers,
          psi = matrix(NA),
          gamma = gamma
        )
      ),
      weights_clusters = list(
        data = lavaan.pl:::lavaanpl_data(
          items_tab,
          x = binary_tab,
          weights = rep(1:3, length.out = n_tab),
          cluster = rep(seq_len(n_tab / 10), each = 10)
        ),
        model = lavaan.pl:::lavaanpl_model(loadings_structure, gamma = gamma)
      ),
      multigroup = list(
        data = lavaan.pl:::lavaanpl_data(
          items_tab,
          x = binary_tab,
          group = rep(c("a", "b"), length.out = n_tab)
        ),
        model = lavaan.pl:::lavaanpl_groups(list(
          lavaan.pl:::lavaanpl_model(loadings_structure, gamma = gamma),
          lavaan.pl:::lavaanpl_model(
            loadings_markers,
            psi = matrix(NA),
            kappa = kappa
          )
        ))
      )
    )
    for (nm in names(cases)) {
      case <- cases[[nm]]
      start <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
        case$data,
        case$model,
        control = lavaanpl_control("QN", maxeval = 1)
      ))
      theta <- start$init + 0.05
      models <- start$model$models
      with_tables <- force_tables(start$cpp_inputs, TRUE)
      with_units <- force_tables(start$cpp_inputs, FALSE)
      pl_tables <- lavaan.pl:::cpp_pl(theta, models, with_tables, 1L)
      pl_units <- lavaan.pl:::cpp_pl(theta, models, with_units, 1L)
      hj_tables <- lavaan.pl:::cpp_sandwich(theta, models, with_tables, TRUE)
      hj_units <- lavaan.pl:::cpp_sandwich(theta, models, with_units, TRUE)
      expect_equal(pl_units$pl, pl_tables$pl, tolerance = 1e-10, info = nm)
      expect_equal(
        pl_units$gradient,
        pl_tables$gradient,
        tolerance = 1e-8,
        info = nm
      )
      expect_equal(hj_units$H, hj_tables$H, tolerance = 1e-8, info = nm)
      expect_equal(hj_units$J, hj_tables$J, tolerance = 1e-8, info = nm)
      expect_equal(
        hj_units$pairvar,
        hj_tables$pairvar,
        tolerance = 1e-8,
        info = nm
      )
    }
  })

  local({
    set.seed(11)
    continuous <- cbind(rnorm(n), rbinom(n, 1, .5))
    items_continuous <- sim_mimic(n, p, continuous, c(.5, -.3), seed = 12)
    data_continuous <- lavaan.pl:::lavaanpl_data(
      items_continuous,
      x = continuous
    )
    expect_false(data_continuous$tables)
    expect_true(data$tables)
    expect_equal(length(data_continuous$freq[[1]]), 0)
    model_continuous <- lavaan.pl:::lavaanpl_model(
      loadings_markers,
      psi = matrix(NA),
      gamma = matrix(NA, 1, 2)
    )
    fit_continuous <- lavaan.pl:::fit_lavaanpl(
      data_continuous,
      model_continuous,
      control = lavaanpl_control("QN")
    )
    vars <- lavaan.pl:::compute_var(fit_continuous)
    se <- vars$se
    gamma <- as.vector(
      lavaan.pl:::vector_to_matrices(
        fit_continuous$model,
        fit_continuous$parameter_vector,
        fit_continuous$data$nthr
      )[[1]]$gamma
    )
    expect_true(all(gamma / tail(se, 2) * sign(c(.5, -.3)) > 3))

    test_units <- lavaan.pl:::compute_plrt(fit_continuous, vars)
    expect_equal(
      test_units$model$df,
      sum(data_continuous$cat - 1) +
        p * 2 +
        p * (p - 1) / 2 -
        fit_continuous$dims$npar
    )
    expect_true(is.finite(test_units$model$stat.scaled))
    expect_true(is.finite(test_units$baseline$stat.scaled))

    fit_sa <- lavaan.pl:::fit_lavaanpl(
      data_continuous,
      model_continuous,
      control = lavaanpl_control("SA", pairs_per_iteration = 4)
    )
    expect_true(fit_sa$sto_fit$converged)
    expect_true(distance_in_se(fit_sa, fit_continuous) < 1)
  })

  local({
    with_missing <- items
    set.seed(13)
    with_missing[sample(length(items), 400)] <- NA
    model_gamma <- lavaan.pl:::lavaanpl_model(
      loadings_structure,
      gamma = matrix(NA, 1, 2)
    )
    data_available <- lavaan.pl:::lavaanpl_data(
      with_missing,
      missing = "available.cases",
      x = binary
    )
    data_pairwise <- lavaan.pl:::lavaanpl_data(
      with_missing,
      missing = "pairwise",
      x = binary
    )
    theta <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
      data_available,
      model_gamma,
      control = lavaanpl_control("QN", maxeval = 1)
    ))$init
    pl_of <- function(x) {
      lavaan.pl:::cpp_pl(theta, list(model_gamma), lavaan.pl:::cpp_inputs(x))$pl
    }
    par <- lavaan.pl:::vector_to_matrices(
      model_gamma,
      theta,
      data_available$nthr
    )
    slopes <- par$lambda %*% par$gamma
    cuts <- split(par$tau, rep(seq_len(p), data_available$cat - 1))
    univariate <- sum(sapply(seq_len(p), function(j) {
      observed <- !is.na(with_missing[, j])
      shift <- as.vector(binary[observed, , drop = FALSE] %*% slopes[j, ])
      bounds <- c(-Inf, cuts[[j]], Inf)
      y <- with_missing[observed, j]
      probability <- pmax(
        pnorm(bounds[y + 2] - shift) - pnorm(bounds[y + 1] - shift),
        1e-15
      )
      sum(data_available$uweights[observed] * log(probability))
    }))
    expect_equal(
      pl_of(data_available) - pl_of(data_pairwise),
      univariate,
      tolerance = 1e-8
    )
    fit_available <- lavaan.pl:::fit_lavaanpl(
      data_available,
      model_gamma,
      control = lavaanpl_control("QN")
    )
    expect_true(
      max(abs(
        lavaan.pl:::cpp_pl(
          fit_available$parameter_vector,
          fit_available$model$models,
          fit_available$cpp_inputs,
          1L
        )$gradient
      )) /
        n <
        1e-4
    )
  })

  local({
    vars <- lavaan.pl:::compute_var(fit)
    test <- lavaan.pl:::compute_plrt(fit, vars)
    expect_equal(
      test$model$df,
      sum(data$cat - 1) + p * 2 + p * (p - 1) / 2 - fit$dims$npar
    )
    expect_equal(test$baseline$df, p * (p - 1) / 2)
    expect_true(test$saturated$logl >= pl_val(fit))
    fit_nested <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(
        loadings_markers,
        psi = matrix(NA),
        gamma = matrix(c(NA, 0), 1, 2)
      ),
      control = lavaanpl_control("QN")
    )
    difference <- lavaan.pl:::compute_plrt(fit_nested, h1 = fit)$model
    expect_equal(difference$stat, 2 * (pl_val(fit) - pl_val(fit_nested)))
    expect_equal(difference$df, 1)
    expect_true(difference$pvalue.scaled < .05)
    fit_without <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(loadings_markers, psi = matrix(NA)),
      control = lavaanpl_control("QN")
    )
    expect_equal(
      lavaan.pl:::compute_plrt(fit_without, h1 = fit_nested)$model$df,
      1
    )
  })

  local({
    expect_true(
      lavInspect(
        pmlsem(
          "f =~ t1 + t2 + t3 + t4\nf ~ x1",
          lavaan::Demo.growth,
          ordered = FALSE,
          do.fit = FALSE
        ),
        "options"
      )$conditional.x
    )

    mimic <- as.data.frame(items)
    names(mimic) <- paste0("y", 1:p)
    for (item in names(mimic)) mimic[[item]] <- ordered(mimic[[item]])
    mimic$x1 <- binary[, 1]
    mimic$x2 <- binary[, 2]
    mimic$y2[1:100] <- NA
    fit_available <- pmlsem(
      "f =~ y1 + y2 + y3 + y4 + y5 + y6\nf ~ x1 + x2",
      mimic,
      missing = "available.cases"
    )
    expect_true(is.finite(as.numeric(logLik(fit_available))))
    expect_equal(
      as.numeric(logLik(fit_available)),
      pl_val(get_lavaanpl_internal(fit_available))
    )
  })

  local({
    set.seed(21)
    age <- round(rnorm(n, 40, 10))
    items_age <- sim_mimic(n, p, cbind(age - 40), -.05, seed = 22)
    model_age <- lavaan.pl:::lavaanpl_model(
      loadings_structure,
      gamma = matrix(NA, 1, 1)
    )
    data_age <- lavaan.pl:::lavaanpl_data(items_age, x = cbind(age))
    fit_raw <- lavaan.pl:::fit_lavaanpl(
      data_age,
      model_age,
      control = lavaanpl_control("QN")
    )
    fit_centred <- lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items_age, x = cbind(age - 40)),
      model_age,
      control = lavaanpl_control("QN")
    )
    fit_scaled <- lavaan.pl:::fit_lavaanpl(
      lavaan.pl:::lavaanpl_data(items_age, x = cbind(1000 * age)),
      model_age,
      control = lavaanpl_control("QN")
    )
    par_raw <- lavaan.pl:::vector_to_matrices(
      fit_raw$model,
      fit_raw$parameter_vector,
      fit_raw$data$nthr
    )[[1]]
    par_centred <- lavaan.pl:::vector_to_matrices(
      fit_centred$model,
      fit_centred$parameter_vector,
      fit_centred$data$nthr
    )[[1]]
    expect_equal(abs(par_raw$lambda), abs(par_centred$lambda), tolerance = 1e-4)
    expect_equal(abs(par_raw$gamma), abs(par_centred$gamma), tolerance = 1e-4)
    expect_equal(
      1000 *
        abs(
          lavaan.pl:::vector_to_matrices(
            fit_scaled$model,
            fit_scaled$parameter_vector,
            fit_scaled$data$nthr
          )[[1]]$gamma
        ),
      abs(par_raw$gamma),
      tolerance = 1e-4
    )
    slopes <- as.vector(par_raw$lambda %*% par_raw$gamma)
    expect_equal(
      par_raw$tau - rep(slopes, each = 3) * 40,
      par_centred$tau,
      tolerance = 1e-4
    )
    pl1 <- function(x) {
      lavaan.pl:::cpp_pl(x$parameter_vector, x$model$models, x$cpp_inputs, 1L)
    }
    expect_equal(pl1(fit_raw)$pl, pl1(fit_centred)$pl, tolerance = 1e-8)
    expect_true(max(abs(pl1(fit_raw)$gradient)) / n < 1e-3)
    fit_saqn <- lavaan.pl:::fit_lavaanpl(
      data_age,
      model_age,
      control = lavaanpl_control("SA-QN", pairs_per_iteration = 4)
    )
    expect_equal(pl1(fit_saqn)$pl, pl1(fit_centred)$pl, tolerance = 1e-8)
    fit_sa <- lavaan.pl:::fit_lavaanpl(
      data_age,
      model_age,
      control = lavaanpl_control("SA", pairs_per_iteration = 4)
    )
    expect_true(fit_sa$sto_fit$converged)
    expect_equal(pl1(fit_sa)$pl, pl1(fit_centred)$pl, tolerance = 1e-4)
    fixed <- lavaan.pl:::lavaanpl_model(
      loadings_structure,
      gamma = matrix(0.01, 1, 1)
    )
    fit_fixed <- lavaan.pl:::fit_lavaanpl(
      data_age,
      fixed,
      control = lavaanpl_control("QN")
    )
    expect_equal(
      as.vector(
        lavaan.pl:::vector_to_matrices(
          fit_fixed$model,
          fit_fixed$parameter_vector,
          fit_fixed$data$nthr
        )[[1]]$gamma
      ),
      0.01
    )
    expect_true(max(abs(pl1(fit_fixed)$gradient)) / n < 1e-3)
    expect_message(
      suppressWarnings(lavaan.pl:::fit_lavaanpl(
        data_age,
        lavaan.pl:::lavaanpl_groups(
          list(lavaan.pl:::lavaanpl_model(
            loadings_structure,
            gamma = matrix(NA, 1, 1)
          )),
          list(A = matrix(replace(numeric(25), 1, 1), 1), b = -1)
        ),
        control = lavaanpl_control("QN", maxeval = 1)
      )),
      "consider centring"
    )
  })
}
