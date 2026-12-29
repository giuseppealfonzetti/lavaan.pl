source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

three_factors <- build_loadings(9, 3, "simple")
three_markers <- replace(three_factors, cbind(c(1, 4, 7), 1:3), 1)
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
regressions <- matrix(0, 3, 3)
regressions[2, 1] <- regressions[3, 1] <- regressions[3, 2] <- NA
residual_covariances <- matrix(0, 9, 9)
residual_covariances[1, 2] <- residual_covariances[2, 1] <- NA
residual_covariances[5, 6] <- residual_covariances[6, 5] <- 0.1

#### vector_to_matrices() and matrices_to_vector() invert each other ####
for (latent_form in c("orthogonal", "lkj", "direct")) {
  for (stdlv in c(TRUE, FALSE)) {
    for (structural in c(FALSE, TRUE)) {
      local({
        lbl <- paste(latent_form, stdlv, structural, sep = "/")
        model <- lavaan.pl:::lavaanpl_model(
          if (stdlv) three_factors else three_markers,
          psi = replace(
            matrix(if (latent_form == "orthogonal") 0 else NA, 3, 3),
            cbind(1:3, 1:3),
            if (stdlv) 1 else NA
          ),
          latcov = if (latent_form == "direct") "direct" else "lkj",
          beta = if (structural) regressions,
          theta = if (structural) residual_covariances
        )
        set.seed(1)
        theta <- runif(
          length(lavaan.pl:::parameter_names(data, model)),
          -0.3,
          0.3
        )
        par <- lavaan.pl:::vector_to_matrices(model, theta, data$nthr)
        expect_equal(
          lavaan.pl:::matrices_to_vector(model, par),
          theta,
          info = lbl
        )
        expect_equal(par$theta[6, 5], if (structural) 0.1 else 0, info = lbl)
      })
    }
  }
}

#### cpp_lkj_inv() inverts correlation matrices including high |rho| and rejects non-PD ####
local({
  m_lkj <- lavaan.pl:::lavaanpl_model(three_factors, latcov = "lkj")
  for (lbl in c("moderate", "high_pos", "mixed_sign")) {
    R <- switch(
      lbl,
      moderate = matrix(c(1, 0.3, -0.2, 0.3, 1, 0.4, -0.2, 0.4, 1), 3, 3),
      high_pos = matrix(c(1, 0.95, 0.9, 0.95, 1, 0.92, 0.9, 0.92, 1), 3, 3),
      mixed_sign = matrix(
        c(1, -0.85, 0.7, -0.85, 1, -0.75, 0.7, -0.75, 1),
        3,
        3
      )
    )
    eta <- lavaan.pl:::cpp_lkj_inv(R)
    expect_equal(length(eta), 3L, info = lbl)
    expect_true(all(is.finite(eta)), info = lbl)
    v <- numeric(length(lavaan.pl:::parameter_blocks(m_lkj, 0L)))
    v[lavaan.pl:::parameter_blocks(m_lkj, 0L) == "corr"] <- eta
    R_back <- lavaan.pl:::vector_to_matrices(m_lkj, v, 0L)$psi
    expect_equal(R_back, R, tolerance = 1e-10, info = lbl)
  }

  non_pd <- matrix(c(1, 0.9, -0.9, 0.9, 1, 0.9, -0.9, 0.9, 1), 3, 3)
  expect_error(lavaan.pl:::cpp_lkj_inv(non_pd), "not positive definite")
})

#### parameter_names() names covariances, regressions, and log standard deviations ####
local({
  expect_equal(
    tail(
      lavaan.pl:::parameter_names(
        data,
        lavaan.pl:::lavaanpl_model(
          three_factors,
          latcov = "direct",
          beta = regressions,
          theta = residual_covariances
        )
      ),
      7
    ),
    c(
      "psi[1,2]",
      "psi[1,3]",
      "psi[2,3]",
      "beta[2,1]",
      "beta[3,1]",
      "beta[3,2]",
      "theta[1,2]"
    )
  )
  expect_equal(
    tail(
      lavaan.pl:::parameter_names(
        data,
        lavaan.pl:::lavaanpl_model(three_markers, psi = matrix(NA, 3, 3))
      ),
      4
    ),
    c("eta[2,3]", "logsd[1]", "logsd[2]", "logsd[3]")
  )
})

#### Two groups split the parameter vector group by group ####
local({
  model <- lavaan.pl:::lavaanpl_model(build_loadings(9, 3, "simple"))
  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items,
    group = rep(c("b", "a"), each = 300)
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(model, model))
  names_one_group <- lavaan.pl:::parameter_names(data_two_groups, model)
  expect_identical(
    lavaan.pl:::parameter_names(data_two_groups, model_two_groups),
    c(names_one_group, paste0(names_one_group, ".g2"))
  )
  set.seed(1)
  theta <- runif(2 * length(names_one_group), -0.3, 0.3)
  par <- lavaan.pl:::vector_to_matrices(
    model_two_groups,
    theta,
    data_two_groups$nthr
  )
  expect_length(par, 2)
  expect_equal(
    par[[2]],
    lavaan.pl:::vector_to_matrices(
      model,
      theta[-seq_along(names_one_group)],
      data_two_groups$nthr
    )
  )
  expect_equal(lavaan.pl:::matrices_to_vector(model_two_groups, par), theta)
})

#### transform_jacobian() matches central differences of transform_parameters() ####
for (parameterization in c("delta", "theta")) {
  local({
    model <- lavaan.pl:::lavaanpl_groups(list(lavaan.pl:::lavaanpl_model(
      replace(build_loadings(8, 4, "simple"), cbind(c(1, 3, 5, 7), 1:4), 1),
      psi = matrix(NA, 4, 4),
      latcov = "lkj",
      delta = if (parameterization == "delta") rep(NA, 8),
      theta = if (parameterization == "theta") diag(NA, 8),
      parameterization = parameterization
    )))
    set.seed(1)
    theta <- runif(length(lavaan.pl:::parameter_blocks(model, 8)), -0.5, 0.5)
    numeric_jacobian <- sapply(seq_along(theta), function(a) {
      h <- replace(numeric(length(theta)), a, 1e-6)
      (lavaan.pl:::transform_parameters(model, theta + h, 8) -
        lavaan.pl:::transform_parameters(model, theta - h, 8)) /
        2e-6
    })
    expect_equal(
      lavaan.pl:::transform_jacobian(model, theta, 8),
      numeric_jacobian,
      tolerance = 1e-6,
      info = parameterization
    )
    expect_error(
      lavaan.pl:::vector_to_matrices(model, theta[-1], 8),
      info = parameterization
    )
  })
}

#### LKJ and direct latent covariances, model matrices, and transformed parameters ####
fit_marker_lkj <- lavaan.pl:::fit_lavaanpl(
  data,
  lavaan.pl:::lavaanpl_model(three_markers, psi = matrix(NA, 3, 3)),
  control = lavaanpl_control("QN")
)

local({
  par <- lavaan.pl:::vector_to_matrices(
    fit_marker_lkj$model,
    fit_marker_lkj$parameter_vector,
    fit_marker_lkj$data$nthr
  )[[1]]
  expect_identical(
    names(par),
    c("tau", "lambda", "psi", "beta", "theta", "nu", "alpha", "delta")
  )
  transformed <- lavaan.pl:::transform_parameters(
    fit_marker_lkj$model,
    fit_marker_lkj$parameter_vector,
    fit_marker_lkj$data$nthr
  )
  n_t <- length(transformed)
  expect_equal(
    transformed[(n_t - 5):(n_t - 3)],
    c(par$psi[1, 2], par$psi[1, 3], par$psi[2, 3])
  )
  expect_equal(tail(transformed, 3), diag(par$psi))
  expect_stdout(print(fit_marker_lkj), "Free parameters")

  check_lkj_vs_direct <- function(stdlv, fit_lkj = NULL) {
    lbl <- paste0("stdlv=", stdlv)
    loadings <- if (stdlv) three_factors else three_markers
    psi <- if (!stdlv) matrix(NA, 3, 3)
    if (is.null(fit_lkj)) {
      fit_lkj <- lavaan.pl:::fit_lavaanpl(
        data,
        lavaan.pl:::lavaanpl_model(loadings, psi),
        control = lavaanpl_control("QN")
      )
    }
    fit_direct <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(loadings, psi, latcov = "direct"),
      control = lavaanpl_control("QN")
    )
    vars_lkj <- lavaan.pl:::compute_var(fit_lkj)
    vars_direct <- lavaan.pl:::compute_var(fit_direct)
    test_columns <- c("stat", "df", "stat.scaled", "df.scaled")
    expect_equal(
      fit_direct$num_fit$value,
      fit_lkj$num_fit$value,
      tolerance = 1e-8,
      info = lbl
    )
    expect_equal(
      lavaan.pl:::transform_parameters(
        fit_direct$model,
        fit_direct$parameter_vector,
        fit_direct$data$nthr
      ),
      lavaan.pl:::transform_parameters(
        fit_lkj$model,
        fit_lkj$parameter_vector,
        fit_lkj$data$nthr
      ),
      tolerance = 1e-4,
      info = lbl
    )
    expect_equal(
      vars_direct$asymptotic_variance,
      vars_lkj$asymptotic_variance,
      tolerance = 1e-3,
      info = lbl
    )
    expect_equal(
      lavaan.pl:::compute_plrt(fit_direct, vars_direct)$model[test_columns],
      lavaan.pl:::compute_plrt(fit_lkj, vars_lkj)$model[test_columns],
      tolerance = 1e-3,
      info = lbl
    )
  }

  check_lkj_vs_direct(FALSE, fit_lkj = fit_marker_lkj)
  if (at_home()) {
    check_lkj_vs_direct(TRUE)
  }
})

#### Direct fixed covariance, saturated SEM equivalence, and fixed residual covariances ####
local({
  model <- lavaan.pl:::lavaanpl_model(three_factors, latcov = "direct")
  names_direct <- lavaan.pl:::parameter_names(data, model)
  fit_fix <- lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_groups(
      list(model),
      list(
        A = matrix(
          replace(
            numeric(length(names_direct)),
            match("psi[1,3]", names_direct),
            1
          ),
          1
        ),
        b = 0
      )
    ),
    control = lavaanpl_control("QN")
  )
  expect_equal(
    lavaan.pl:::vector_to_matrices(
      fit_fix$model,
      fit_fix$parameter_vector,
      fit_fix$data$nthr
    )[[1]]$psi[1, 3],
    0
  )

  fixed_and_free <- matrix(0, 9, 9)
  fixed_and_free[1, 2] <- fixed_and_free[2, 1] <- 0.1
  fixed_and_free[4, 7] <- fixed_and_free[7, 4] <- NA
  fit_rc <- lavaan.pl:::fit_lavaanpl(
    data,
    lavaan.pl:::lavaanpl_model(
      three_factors,
      beta = regressions,
      theta = fixed_and_free
    ),
    control = lavaanpl_control("QN")
  )
  expect_equal(
    lavaan.pl:::vector_to_matrices(
      fit_rc$model,
      fit_rc$parameter_vector,
      fit_rc$data$nthr
    )[[1]]$theta[2, 1],
    0.1
  )

  if (at_home()) {
    fit_saturated <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(
        three_markers,
        psi = diag(NA, 3),
        beta = regressions
      ),
      control = lavaanpl_control("QN")
    )
    fit_restricted <- lavaan.pl:::fit_lavaanpl(
      data,
      lavaan.pl:::lavaanpl_model(
        three_markers,
        psi = diag(NA, 3),
        beta = replace(regressions, 3, 0)
      ),
      control = lavaanpl_control("QN")
    )
    par_saturated <- lavaan.pl:::vector_to_matrices(
      fit_saturated$model,
      fit_saturated$parameter_vector,
      fit_saturated$data$nthr
    )[[1]]
    total_effects <- solve(diag(3) - par_saturated$beta)
    expect_equal(
      fit_saturated$num_fit$value,
      fit_marker_lkj$num_fit$value,
      tolerance = 1e-6
    )
    expect_equal(
      total_effects %*% par_saturated$psi %*% t(total_effects),
      lavaan.pl:::vector_to_matrices(
        fit_marker_lkj$model,
        fit_marker_lkj$parameter_vector,
        fit_marker_lkj$data$nthr
      )[[1]]$psi,
      tolerance = 1e-3
    )
    expect_equal(
      lavaan.pl:::compute_plrt(fit_saturated)$model$stat,
      lavaan.pl:::compute_plrt(fit_marker_lkj)$model$stat,
      tolerance = 1e-4
    )
    expect_equal(
      lavaan.pl:::compute_plrt(fit_restricted, h1 = fit_marker_lkj)$model[c(
        "stat",
        "df"
      )],
      lavaan.pl:::compute_plrt(fit_restricted, h1 = fit_saturated)$model[c(
        "stat",
        "df"
      )],
      tolerance = 1e-4
    )
  }
})

#### R and C++ read the engine parameter vector in the same order ####
if (at_home()) {
  local({
    set.seed(1)
    pop <- "f1 =~ .8*y1 + .7*y2 + .6*y3
            f2 =~ .7*y4 + .6*y5 + .8*y6
            f3 =~ .7*y7 + .6*y8 + .5*y9
            f3 ~ .4*f1
            f1 ~~ .3*f2
            f1 ~ .3*x1"
    latent <- lavaan::simulateData(pop, sample.nobs = 400)
    d <- latent
    y <- paste0("y", 1:9)
    for (v in y) {
      d[[v]] <- cut(latent[[v]], c(-Inf, -.5, .4, Inf), labels = FALSE)
    }
    d$g <- rep(1:2, 200)
    mixed <- d
    mixed[c("y2", "y5")] <- latent[c("y2", "y5")]
    dense <- "f1 =~ y1 + y2 + y3
              f2 =~ y4 + y5 + y6
              f3 =~ y7 + y8 + y9
              f3 ~ f1
              f1 ~~ f2
              y1 ~~ y4
              f1 ~ x1
              y2 ~ x1"
    build <- function(model, data = d, ordered = y, ...) {
      pmlsem(
        model,
        data = data,
        ordered = ordered,
        do.fit = FALSE,
        ...
      )
    }
    fits <- list(
      dense_delta = build(dense),
      dense_theta = build(dense, parameterization = "theta"),
      mixed_mg = build(
        "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8\n y1 ~~ y6\n f1 ~ x1\n y3 ~ x1",
        data = mixed,
        ordered = setdiff(y, c("y2", "y5")),
        group = "g",
        group.equal = c("loadings", "intercepts")
      ),
      phantom_sg = build(
        "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8\n y9 ~ f1\n f2 ~ y9"
      ),
      phantom_mg = build(
        "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8\n y9 ~ f1\n f2 ~ y9",
        group = "g"
      )
    )
    for (nm in names(fits)) {
      fit <- fits[[nm]]
      internal <- get_lavaanpl_internal(fit)
      map <- internal$lavaan_map
      lc <- internal$lincon
      start <- lavaan.pl:::prepare_initial_values(internal, NULL, FALSE)
      vector <- lavaan.pl:::expand_free_vector(
        lc,
        start[lc$free_idx] + runif(length(lc$free_idx), -0.1, 0.1)
      )
      reduced <- lavaan.pl:::cpp_reduced_form(
        vector,
        internal$model$models,
        internal$cpp_inputs
      )
      x <- as.vector(lavaan.pl:::engine_rows_to_lavaan(
        as.matrix(lavaan.pl:::transform_parameters(
          internal$model,
          vector,
          internal$data$nthr
        )),
        map$idx,
        map$n_free
      ))
      lav_model <- lavaan::lav_model_set_parameters(fit@Model, x)
      implied <- lavaan::lav_model_implied(lav_model)
      expect_equal(sort(map$idx[map$idx > 0]), seq_len(map$n_free), info = nm)
      cx <- lav_model@conditional.x
      p <- internal$data$p
      nx <- ncol(internal$data$X)
      numeric_items <- internal$data$cat == 1
      nthr <- sum(internal$data$cat - 1)
      size <- nthr + p * nx + 2 * sum(numeric_items)
      npairs <- p * (p - 1) / 2
      for (g in seq_len(internal$data$ngroups)) {
        S <- if (cx) implied$res.cov[[g]] else implied$cov[[g]]
        th <- if (cx) implied$res.th[[g]] else implied$th[[g]]
        th_idx <- lav_model@th.idx[[g]]
        sd <- sqrt(diag(S))
        lbl <- paste0(nm, "/g", g)
        expect_equal(
          reduced$rho[(g - 1) * npairs + seq_len(npairs)],
          stats::cov2cor(S)[upper.tri(S)],
          info = lbl
        )
        expect_equal(
          reduced$tau[(g - 1) * size + seq_len(size)],
          c(
            th[th_idx > 0] / sd[th_idx[th_idx > 0]],
            if (cx) as.vector(implied$res.slopes[[g]] / sd),
            th[th_idx == 0] / sd[numeric_items],
            1 / sd[numeric_items]
          ),
          info = lbl
        )
      }
    }
  })
}
