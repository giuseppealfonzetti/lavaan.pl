source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

loadings_structure <- build_loadings(9, 3, "simple")
loadings_structure[4, 1] <- NA
loadings_markers <- replace(loadings_structure, cbind(c(1, 4, 7), 1:3), 1)
latent_correlations <- matrix(.3, 3, 3)
diag(latent_correlations) <- 1
items <- sim_ordinal_data(
  80,
  gen_loadings(loadings_structure, seed = 1, lb = .4, ub = .8),
  c(-1, 0.3, 1),
  latent_correlations,
  seed = 3
)
items[, 1:3] <- 1 * (items[, 1:3] >= 2)
items_missing <- items
set.seed(4)
items_missing[sample(length(items_missing), 40)] <- NA
data_missing <- lavaan.pl:::lavaanpl_data(
  items_missing,
  missing = "available.cases"
)
regressions <- matrix(0, 3, 3)
regressions[2, 1] <- regressions[3, 1] <- regressions[3, 2] <- NA
residual_covariances <- matrix(0, 9, 9)
residual_covariances[1, 2] <- residual_covariances[2, 1] <- NA
residual_covariances[5, 6] <- residual_covariances[6, 5] <- 0.1

unit_scores <- function(fit, theta) {
  data <- fit$data
  t(vapply(
    seq_len(data$n),
    function(i) {
      response <- data$Y[i, , drop = FALSE]
      unit_data <- lapply(fit$cpp_inputs, function(x) {
        x$FREQ[] <- 0
        x$UFREQ[] <- 0
        x$WEIGHTS[] <- 0
        x
      })
      group <- data$group[i] + 1
      if (any(data$numeric)) {
        unit_data[[group]]$WEIGHTS[sum(
          data$group[seq_len(i)] == data$group[i]
        )] <- 1
      }
      stratum <- data$stratum[i]
      freq <- lavaan.pl:::cpp_pairs_freq(response, data$cat)
      ufreq <- unlist(lapply(seq_len(data$p), function(j) {
        data$uweights[i] *
          (seq_len(data$cat[j]) - 1 == response[j] & !is.na(response[j]))
      }))
      unit_data[[group]]$FREQ[stratum * length(freq) + seq_along(freq)] <- freq
      if (length(unit_data[[group]]$UFREQ)) {
        unit_data[[group]]$UFREQ[
          stratum * length(ufreq) + seq_along(ufreq)
        ] <- ufreq
      }
      lavaan.pl:::cpp_pl(theta, fit$model$models, unit_data, 1L)$gradient
    },
    numeric(length(theta))
  ))
}

pair_gradients <- function(fit, theta) {
  data <- fit$data
  first_item <- unlist(lapply(2:data$p, function(k) rep(k, k - 1)))
  second_item <- unlist(lapply(2:data$p, function(k) seq_len(k - 1)))
  pair_offsets <- cumsum(c(0, data$cat[first_item] * data$cat[second_item]))
  item_offsets <- cumsum(c(0, data$cat))
  stacked <- function(cells, size, strata) {
    unlist(lapply(seq_len(strata) - 1, function(t) t * size + cells))
  }
  Reduce(
    cbind,
    lapply(seq_along(fit$cpp_inputs), function(group) {
      group_data <- fit$cpp_inputs[[group]]
      strata <- ncol(group_data$STRATA)
      gradient <- function(freq, ufreq) {
        cpp_data <- lapply(fit$cpp_inputs, function(x) {
          x$FREQ[] <- 0
          x$UFREQ[] <- 0
          x
        })
        cpp_data[[group]]$FREQ <- freq
        cpp_data[[group]]$UFREQ <- ufreq
        lavaan.pl:::cpp_pl(theta, fit$model$models, cpp_data, 1L)$gradient
      }
      univariate <- sapply(seq_len(data$p), function(j) {
        cells <- stacked(
          item_offsets[j] + seq_len(data$cat[j]),
          sum(data$cat),
          strata
        )
        gradient(
          0 * group_data$FREQ,
          replace(0 * group_data$UFREQ, cells, group_data$UFREQ[cells])
        )
      })
      sapply(seq_along(first_item), function(r) {
        cells <- stacked(
          (pair_offsets[r] + 1):pair_offsets[r + 1],
          max(pair_offsets),
          strata
        )
        gradient(
          replace(0 * group_data$FREQ, cells, group_data$FREQ[cells]),
          0 * group_data$UFREQ
        ) +
          (univariate[, first_item[r]] + univariate[, second_item[r]]) /
            (data$p - 1)
      })
    })
  )
}

expect_derivatives <- function(fit, info = NA, check_clamp = FALSE) {
  block <- lavaan.pl:::parameter_blocks(fit$model, sum(fit$data$cat - 1))
  size <- function(name) sum(block == name)
  theta <- numeric(length(block))
  theta[block == "tau"] <- unlist(rep(
    lapply(fit$data$cat - 1, function(m) seq(-0.8, 0.8, length.out = m)),
    fit$data$ngroups
  ))
  theta[block == "lambda"] <- seq(.4, .6, length.out = size("lambda"))
  theta[block == "corr"] <- seq(.05, .15, length.out = size("corr"))
  theta[block == "logsd"] <- -.5
  theta[block == "beta"] <- seq(.2, .3, length.out = size("beta"))
  theta[block == "rescov"] <- .05
  theta[block == "nu"] <- seq(-.2, .2, length.out = size("nu"))
  theta[block == "alpha"] <- seq(.3, -.2, length.out = size("alpha"))
  theta[block == "scale"] <- seq(-.1, .1, length.out = size("scale"))
  theta[block == "gamma"] <- seq(.4, -.3, length.out = size("gamma"))
  theta[block == "kappa"] <- seq(-.2, .3, length.out = size("kappa"))

  pl <- function(x, order) {
    lavaan.pl:::cpp_pl(x, fit$model$models, fit$cpp_inputs, order)
  }
  rho <- function(x) {
    lavaan.pl:::cpp_reduced_form(x, fit$model$models, fit$cpp_inputs)
  }
  gradient <- pl(theta, 1L)$gradient
  if (check_clamp) {
    expect_equal(pl(theta, -1L), pl(theta, 0L), info = info)
    expect_equal(pl(theta, 2L), pl(theta, 1L), info = info)
  }
  need_pairvar <- !any(fit$data$numeric)
  hj <- lavaan.pl:::cpp_sandwich(
    theta,
    fit$model$models,
    fit$cpp_inputs,
    need_pairvar
  )
  hessian_numeric <- -numDeriv::jacobian(
    function(x) pl(x, 1L)$gradient,
    theta
  ) /
    fit$data$n
  scores <- unit_scores(fit, theta)
  expect_equal(
    gradient,
    numDeriv::grad(function(x) pl(x, 0L)$pl, theta),
    tolerance = 1e-6,
    info = info
  )
  expect_equal(
    hj$H,
    (hessian_numeric + t(hessian_numeric)) / 2,
    tolerance = 1e-6,
    info = info
  )
  expect_equal(hj$gradient, gradient, info = info)
  expect_equal(colSums(scores), gradient, info = info)
  expect_equal(hj$J, crossprod(scores) / fit$data$n, info = info)
  if (need_pairvar) {
    per_pair <- pair_gradients(fit, theta)
    expect_equal(rowSums(per_pair), gradient, info = info)
    expect_equal(hj$pairvar, tcrossprod(per_pair), info = info)
  }
  expect_equal(
    rho(theta)$jacobian,
    numDeriv::jacobian(function(x) rho(x)$rho, theta),
    tolerance = 1e-6,
    info = info
  )
  expect_equal(
    rho(theta)$tau_jacobian,
    numDeriv::jacobian(function(x) rho(x)$tau, theta),
    tolerance = 1e-6,
    info = info
  )
}

engine_only <- function(data, model) {
  suppressWarnings(lavaan.pl:::fit_lavaanpl(
    data,
    model,
    control = lavaanpl_control("QN", maxeval = 1)
  ))
}

build_latent_model <- function(latent_form, stdlv, structural) {
  lavaan.pl:::lavaanpl_model(
    if (stdlv) loadings_structure else loadings_markers,
    psi = replace(
      matrix(if (latent_form == "orthogonal") 0 else NA, 3, 3),
      cbind(1:3, 1:3),
      if (stdlv) 1 else NA
    ),
    latcov = if (latent_form == "direct") "direct" else "lkj",
    beta = if (structural) regressions,
    theta = if (structural) residual_covariances
  )
}

build_mean_scale_model <- function(parameterization, latent_form, structural) {
  rescov <- if (structural) residual_covariances else diag(0, 9)
  if (parameterization == "theta") {
    diag(rescov) <- c(NA, 1.2, NA, 1, NA, 0.8, NA, 1, NA)
  }
  lavaan.pl:::lavaanpl_model(
    loadings_markers,
    psi = matrix(NA, 3, 3),
    latcov = latent_form,
    beta = if (structural) regressions,
    theta = if (structural || parameterization == "theta") rescov,
    parameterization = parameterization,
    nu = c(NA, 0.1, NA, NA, 0, NA, -0.1, NA, NA),
    alpha = c(NA, 0.2, NA),
    delta = if (parameterization == "delta") {
      c(NA, 1.1, NA, NA, 1, NA, 0.9, NA, NA)
    }
  )
}

#### Gradient, H, J, and Jacobians across latent forms, scales, and two groups ####
local({
  cran_latent <- list(
    list(form = "orthogonal", stdlv = TRUE, structural = FALSE, clamp = TRUE),
    list(form = "lkj", stdlv = TRUE, structural = TRUE, clamp = FALSE),
    list(form = "lkj", stdlv = FALSE, structural = FALSE, clamp = FALSE),
    list(form = "direct", stdlv = FALSE, structural = TRUE, clamp = FALSE)
  )
  for (case in cran_latent) {
    lbl <- paste(case$form, case$stdlv, case$structural, sep = "/")
    expect_derivatives(
      engine_only(
        data_missing,
        build_latent_model(case$form, case$stdlv, case$structural)
      ),
      info = lbl,
      check_clamp = case$clamp
    )
  }

  cran_scales <- list(
    list(par = "delta", form = "lkj", structural = TRUE),
    list(par = "theta", form = "direct", structural = TRUE),
    list(par = "theta", form = "lkj", structural = FALSE)
  )
  for (case in cran_scales) {
    lbl <- paste(case$par, case$form, case$structural, sep = "/")
    expect_derivatives(
      engine_only(
        data_missing,
        build_mean_scale_model(case$par, case$form, case$structural)
      ),
      info = lbl
    )
  }

  data_two_groups <- lavaan.pl:::lavaanpl_data(
    items_missing,
    missing = "available.cases",
    group = rep(c("a", "b"), length.out = nrow(items_missing))
  )
  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(
    lavaan.pl:::lavaanpl_model(loadings_structure, latcov = "direct"),
    lavaan.pl:::lavaanpl_model(
      loadings_markers,
      psi = matrix(NA, 3, 3),
      parameterization = "theta",
      theta = diag(c(NA, 1, NA, 1, 1, 1, 1, 1, 1)),
      nu = c(NA, 0.1, rep(0, 7)),
      alpha = c(NA, 0, 0.2)
    )
  ))
  expect_derivatives(
    engine_only(data_two_groups, model_two_groups),
    info = "two_groups_mixed_par"
  )
})

#### High-|rho| bivariate normal derivatives across the 0.7 asymptotic switch ####
local({
  bin2 <- matrix(c(0, 0, 0, 1, 1, 0, 1, 1), ncol = 2, byrow = TRUE)
  data_hi <- lavaan.pl:::lavaanpl_data(bin2)
  cpp_data <- lavaan.pl:::cpp_inputs(data_hi)[[1]]
  sat <- function(x, order) {
    lavaan.pl:::cpp_saturated(x[1:2], x[3], cpp_data, order, FALSE)
  }
  for (r in c(0.65, 0.75, 0.85, -0.65, -0.75, -0.85)) {
    lbl <- sprintf("rho=%+.2f", r)
    pt <- c(-0.3, 0.5, r)
    res <- sat(pt, 2L)
    expect_equal(
      res$gradient,
      numDeriv::grad(function(x) sat(x, 0L)$ll, pt),
      tolerance = 1e-4,
      info = lbl
    )
    h_num <- -numDeriv::jacobian(function(x) sat(x, 1L)$gradient, pt)
    expect_equal(
      cbind(res$htt, res$htr),
      h_num[1:2, ],
      tolerance = 1e-4,
      info = lbl
    )
    expect_equal(res$hrr, h_num[3, 3], tolerance = 1e-4, info = lbl)
  }
})

#### Frequency weights, design weights, and clusters in H and J ####
local({
  items_complete <- items[, 4:9]
  n_c <- nrow(items_complete)
  model <- lavaan.pl:::lavaanpl_model(build_loadings(6, 2, "simple"))
  set.seed(2)
  weights <- sample(1:3, n_c, replace = TRUE)
  fit_weighted <- engine_only(
    lavaan.pl:::lavaanpl_data(
      items_complete,
      weights = weights,
      weights_type = "frequency"
    ),
    model
  )
  fit_replicated <- engine_only(
    lavaan.pl:::lavaanpl_data(items_complete[rep(seq_len(n_c), weights), ]),
    model
  )
  theta <- fit_weighted$init + 0.05
  hj_weighted <- lavaan.pl:::cpp_sandwich(
    theta,
    fit_weighted$model$models,
    fit_weighted$cpp_inputs
  )
  hj_replicated <- lavaan.pl:::cpp_sandwich(
    theta,
    fit_replicated$model$models,
    fit_replicated$cpp_inputs
  )
  expect_equal(hj_weighted$H, hj_replicated$H)
  expect_equal(hj_weighted$J, hj_replicated$J)

  clusters <- rep(1:16, length.out = n_c)
  fit_unweighted <- engine_only(
    lavaan.pl:::lavaanpl_data(items_complete),
    model
  )
  fit_clustered <- engine_only(
    lavaan.pl:::lavaanpl_data(
      items_complete,
      weights = weights,
      cluster = clusters
    ),
    model
  )
  theta_u <- fit_unweighted$init + 0.05
  hj_cl <- lavaan.pl:::cpp_sandwich(
    theta_u,
    fit_clustered$model$models,
    fit_clustered$cpp_inputs
  )
  weighted_scores <- unit_scores(fit_unweighted, theta_u) *
    fit_clustered$data$weights
  cluster_totals <- rowsum(weighted_scores, clusters)
  cluster_totals <- sweep(cluster_totals, 2, colMeans(cluster_totals))
  expect_equal(hj_cl$J, 16 / 15 * crossprod(cluster_totals) / n_c)
  expect_equal(hj_cl$gradient, colSums(weighted_scores))

  model_two_groups <- lavaan.pl:::lavaanpl_groups(list(model, model))
  group <- rep(1:2, each = n_c / 2)
  clusters_g <- rep(1:8, length.out = n_c)
  fit_unclustered <- engine_only(
    lavaan.pl:::lavaanpl_data(items_complete, group = group),
    model_two_groups
  )
  fit_cl_g <- engine_only(
    lavaan.pl:::lavaanpl_data(
      items_complete,
      cluster = clusters_g,
      group = group
    ),
    model_two_groups
  )
  theta_g <- fit_unclustered$init + 0.05
  hj_g <- lavaan.pl:::cpp_sandwich(
    theta_g,
    fit_cl_g$model$models,
    fit_cl_g$cpp_inputs
  )
  scores_g <- unit_scores(fit_unclustered, theta_g)
  within_group <- lapply(1:2, function(g) {
    ct <- rowsum(scores_g[group == g, ], clusters_g[group == g])
    ct <- sweep(ct, 2, colMeans(ct))
    8 / 7 * crossprod(ct)
  })
  expect_equal(hj_g$J, (within_group[[1]] + within_group[[2]]) / n_c)
})

#### Gradient and blocks of the Hessian of the saturated ordinal model ####
local({
  data <- lavaan.pl:::lavaanpl_data(
    items_missing[, 4:9],
    missing = "available.cases"
  )
  cpp_data <- lavaan.pl:::cpp_inputs(data)[[1]]
  nthr <- sum(data$cat - 1)
  thresholds_and_correlations <- c(
    unlist(lapply(data$cat - 1, function(m) seq(-0.8, 0.8, length.out = m))),
    seq(.1, .3, length.out = 15)
  )
  saturated <- function(x, order) {
    lavaan.pl:::cpp_saturated(
      x[1:nthr],
      x[-(1:nthr)],
      cpp_data,
      order,
      FALSE
    )
  }
  fit <- saturated(thresholds_and_correlations, 2L)
  hessian_numeric <- -numDeriv::jacobian(
    function(x) saturated(x, 1L)$gradient,
    thresholds_and_correlations
  )
  correlations_block <- hessian_numeric[-(1:nthr), -(1:nthr)]
  expect_equal(
    fit$gradient,
    numDeriv::grad(
      function(x) saturated(x, 0L)$ll,
      thresholds_and_correlations
    ),
    tolerance = 1e-6
  )
  expect_equal(
    cbind(fit$htt, fit$htr),
    hessian_numeric[1:nthr, ],
    tolerance = 1e-6
  )
  expect_equal(fit$hrr, diag(correlations_block), tolerance = 1e-6)
  expect_true(
    max(abs(correlations_block - diag(diag(correlations_block)))) < 1e-6
  )
})

#### Extended grids with covariates, numeric items, phantoms, and saturated models ####
if (at_home()) {
  local({
    for (case in list(
      list(form = "orthogonal", stdlv = FALSE, structural = TRUE),
      list(form = "lkj", stdlv = FALSE, structural = TRUE),
      list(form = "direct", stdlv = TRUE, structural = TRUE)
    )) {
      lbl <- paste(case$form, case$stdlv, case$structural, sep = "/")
      expect_derivatives(
        engine_only(
          data_missing,
          build_latent_model(case$form, case$stdlv, case$structural)
        ),
        info = lbl
      )
    }
    expect_derivatives(
      engine_only(
        data_missing,
        build_mean_scale_model("delta", "direct", TRUE)
      ),
      info = "delta/direct/TRUE"
    )
  })

  local({
    set.seed(5)
    covariates <- cbind(
      rbinom(nrow(items_missing), 1, .5),
      sample(c(-1, 0, 2), nrow(items_missing), TRUE)
    )
    data_covariates <- lavaan.pl:::lavaanpl_data(
      items_missing,
      missing = "available.cases",
      x = covariates
    )
    gamma <- matrix(c(NA, NA, 0.2, NA, 0, NA), 3, 2)
    kappa <- matrix(0, 9, 2)
    kappa[c(1, 4), 1] <- NA
    kappa[6, 2] <- 0.1
    kappa[8, 2] <- NA
    for (latent_form in c("lkj", "direct")) {
      for (stdlv in c(TRUE, FALSE)) {
        lbl <- paste("cov", latent_form, stdlv, sep = "/")
        expect_derivatives(
          engine_only(
            data_covariates,
            lavaan.pl:::lavaanpl_model(
              if (stdlv) loadings_structure else loadings_markers,
              psi = if (!stdlv) matrix(NA, 3, 3),
              latcov = latent_form,
              beta = regressions,
              theta = residual_covariances,
              gamma = gamma,
              kappa = kappa
            )
          ),
          info = lbl
        )
      }
    }
    expect_derivatives(
      engine_only(
        data_covariates,
        lavaan.pl:::lavaanpl_model(
          loadings_markers,
          psi = matrix(NA, 3, 3),
          parameterization = "theta",
          theta = diag(c(NA, 1.2, NA, 1, NA, 0.8, NA, 1, NA)),
          nu = c(NA, 0.1, NA, NA, 0, NA, -0.1, NA, NA),
          alpha = c(NA, 0.2, NA),
          gamma = gamma,
          kappa = kappa
        )
      ),
      info = "cov/theta"
    )
    expect_derivatives(
      engine_only(
        data_covariates,
        lavaan.pl:::lavaanpl_model(
          loadings_markers,
          psi = matrix(NA, 3, 3),
          beta = regressions,
          nu = c(NA, 0.1, NA, NA, 0, NA, -0.1, NA, NA),
          alpha = c(NA, 0.2, NA),
          delta = c(NA, 1.1, NA, NA, 1, NA, 0.9, NA, NA),
          gamma = gamma,
          kappa = kappa
        )
      ),
      info = "cov/delta_means"
    )
    data_covariate_groups <- lavaan.pl:::lavaanpl_data(
      items_missing,
      missing = "available.cases",
      group = rep(c("a", "b"), length.out = nrow(items_missing)),
      x = covariates
    )
    expect_derivatives(
      engine_only(
        data_covariate_groups,
        lavaan.pl:::lavaanpl_groups(list(
          lavaan.pl:::lavaanpl_model(loadings_structure, gamma = gamma),
          lavaan.pl:::lavaanpl_model(loadings_structure, kappa = kappa)
        ))
      ),
      info = "cov/groups"
    )
  })

  local({
    numeric_items <- c(
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      TRUE
    )
    set.seed(6)
    mixed <- items
    mixed[, numeric_items] <- 0.5 *
      mixed[, numeric_items] +
      rnorm(3 * nrow(items))
    mixed[sample(length(mixed), 30)] <- NA
    covariates <- cbind(rnorm(nrow(items)), rbinom(nrow(items), 1, .5))
    data_mixed <- lavaan.pl:::lavaanpl_data(
      mixed,
      missing = "pairwise",
      numeric = numeric_items
    )
    data_covariates <- lavaan.pl:::lavaanpl_data(
      mixed,
      missing = "pairwise",
      numeric = numeric_items,
      x = covariates
    )
    data_groups <- lavaan.pl:::lavaanpl_data(
      mixed,
      missing = "pairwise",
      numeric = numeric_items,
      x = covariates,
      group = rep(c("a", "b"), length.out = nrow(items))
    )
    gamma <- matrix(c(NA, NA, 0.2, NA, 0, NA), 3, 2)
    kappa <- matrix(0, 9, 2)
    kappa[c(1, 2), 1] <- NA
    kappa[5, 2] <- NA
    mixed_rescov <- replace(
      residual_covariances,
      cbind(which(numeric_items), which(numeric_items)),
      NA
    )
    for (case in list(
      list(form = "lkj", stdlv = TRUE, structural = FALSE),
      list(form = "direct", stdlv = FALSE, structural = TRUE)
    )) {
      expect_derivatives(
        engine_only(
          data_mixed,
          lavaan.pl:::lavaanpl_model(
            if (case$stdlv) loadings_structure else loadings_markers,
            psi = if (!case$stdlv) matrix(NA, 3, 3),
            latcov = case$form,
            beta = if (case$structural) regressions,
            theta = if (case$structural) mixed_rescov,
            numeric = numeric_items
          )
        ),
        info = paste("mixed", case$form, case$stdlv, case$structural, sep = "/")
      )
    }
    for (latent_form in c("lkj", "direct")) {
      for (stdlv in c(TRUE, FALSE)) {
        expect_derivatives(
          engine_only(
            data_covariates,
            lavaan.pl:::lavaanpl_model(
              if (stdlv) loadings_structure else loadings_markers,
              psi = if (!stdlv) matrix(NA, 3, 3),
              latcov = latent_form,
              beta = regressions,
              theta = mixed_rescov,
              gamma = gamma,
              kappa = kappa,
              numeric = numeric_items
            )
          ),
          info = paste("mixed_cov", latent_form, stdlv, sep = "/")
        )
      }
    }
    rescov_theta <- diag(c(NA, 1.2, NA, 1, NA, 0.8, NA, 1, NA))
    rescov_theta[1, 2] <- rescov_theta[2, 1] <- NA
    expect_derivatives(
      engine_only(
        data_covariates,
        lavaan.pl:::lavaanpl_model(
          loadings_markers,
          psi = matrix(NA, 3, 3),
          parameterization = "theta",
          theta = rescov_theta,
          nu = c(NA, 0.1, NA, NA, NA, NA, -0.1, NA, NA),
          alpha = c(NA, 0.2, NA),
          gamma = gamma,
          kappa = kappa,
          numeric = numeric_items
        )
      ),
      info = "mixed/theta"
    )
    expect_derivatives(
      engine_only(
        data_covariates,
        lavaan.pl:::lavaanpl_model(
          loadings_markers,
          psi = matrix(NA, 3, 3),
          beta = regressions,
          nu = c(NA, 0.1, NA, NA, 0.2, NA, -0.1, NA, NA),
          alpha = c(NA, 0.2, NA),
          theta = diag(c(NA, 0, 0, 0, 1.3^2, 0, 0, 0, NA)),
          delta = c(1, 1.1, NA, NA, 1, NA, 0.9, NA, NA),
          gamma = gamma,
          kappa = kappa,
          numeric = numeric_items
        )
      ),
      info = "mixed/delta_means"
    )
    expect_derivatives(
      engine_only(
        data_groups,
        lavaan.pl:::lavaanpl_groups(list(
          lavaan.pl:::lavaanpl_model(
            loadings_structure,
            gamma = gamma,
            numeric = numeric_items
          ),
          lavaan.pl:::lavaanpl_model(
            loadings_structure,
            kappa = kappa,
            numeric = numeric_items
          )
        ))
      ),
      info = "mixed/groups"
    )
    phantoms <- cbind(
      replace(loadings_markers, cbind(c(2, 5), c(1, 2)), 0),
      0,
      0
    )
    phantoms[2, 4] <- phantoms[5, 5] <- 1
    phantom_regressions <- matrix(0, 5, 5)
    phantom_regressions[4, 1] <- phantom_regressions[4, 2] <-
      phantom_regressions[3, 4] <- phantom_regressions[5, 4] <- NA
    phantom_covariances <- diag(c(NA, NA, NA, 1, NA))
    phantom_covariances[1, 2] <- phantom_covariances[2, 1] <- NA
    for (parameterization in c("delta", "theta")) {
      expect_derivatives(
        engine_only(
          data_covariates,
          lavaan.pl:::lavaanpl_model(
            phantoms,
            psi = phantom_covariances,
            beta = phantom_regressions,
            theta = diag(c(NA, 0, 1, 1, 0, 1, 1, 1, NA)),
            delta = if (parameterization == "delta") replace(rep(1, 9), 2, NA),
            implied = if (parameterization == "delta") c(NA, NA, NA, 2, NA),
            gamma = rbind(gamma, c(NA, 0), 0),
            kappa = replace(kappa, cbind(2, 1), 0),
            latcov = "direct",
            parameterization = parameterization,
            numeric = numeric_items
          )
        ),
        info = paste0("phantom/", parameterization)
      )
    }
  })

  local({
    set.seed(8)
    numeric_items <- c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE)
    mixed <- items[, 4:9]
    mixed[, numeric_items] <- mixed[, numeric_items] + rnorm(2 * nrow(mixed))
    mixed[sample(length(mixed), 20)] <- NA
    covariates <- cbind(rnorm(nrow(mixed)), rbinom(nrow(mixed), 1, .5))
    cases <- list(
      discrete_cov = lavaan.pl:::lavaanpl_data(
        items[, 4:9],
        x = covariates[, 2, drop = FALSE]
      ),
      avail_cov = lavaan.pl:::lavaanpl_data(
        items_missing[, 4:9],
        missing = "available.cases",
        x = covariates[, 2, drop = FALSE]
      ),
      cont_cov = lavaan.pl:::lavaanpl_data(items[, 4:9], x = covariates),
      mixed_pw = lavaan.pl:::lavaanpl_data(
        mixed,
        missing = "pairwise",
        numeric = numeric_items
      ),
      mixed_cov = lavaan.pl:::lavaanpl_data(
        mixed,
        missing = "pairwise",
        numeric = numeric_items,
        x = covariates
      )
    )
    for (nm in names(cases)) {
      data <- cases[[nm]]
      numeric_item <- data$numeric
      nx <- ncol(data$X)
      cpp_data <- lavaan.pl:::cpp_inputs(data)[[1]]
      items_block <- c(
        unlist(lapply(
          (data$cat - 1)[!numeric_item],
          function(m) seq(-0.8, 0.8, length.out = m)
        )),
        seq(-.1, .2, length.out = 6 * nx),
        rep(-.3, sum(numeric_item)),
        rep(.9, sum(numeric_item))
      )
      ni <- length(items_block)
      point <- c(items_block, seq(.1, .3, length.out = 15))
      saturated <- function(x, order, scores = FALSE) {
        lavaan.pl:::cpp_saturated(x[1:ni], x[-(1:ni)], cpp_data, order, scores)
      }
      at_point <- saturated(point, 2L)
      expect_equal(
        at_point$gradient,
        numDeriv::grad(function(x) saturated(x, 0L)$ll, point),
        tolerance = 1e-6,
        info = nm
      )
      hessian_numeric <- -numDeriv::jacobian(
        function(x) saturated(x, 1L)$gradient,
        point
      )
      hessian_numeric <- (hessian_numeric + t(hessian_numeric)) / 2
      expect_equal(
        at_point$htt,
        hessian_numeric[1:ni, 1:ni],
        tolerance = 1e-5,
        info = nm
      )
      expect_equal(
        at_point$htr,
        hessian_numeric[1:ni, -(1:ni)],
        tolerance = 1e-5,
        info = nm
      )
      expect_equal(
        at_point$hrr,
        diag(hessian_numeric[-(1:ni), -(1:ni)]),
        tolerance = 1e-5,
        info = nm
      )
      with_scores <- saturated(point, 1L, TRUE)
      weights_rows <- cpp_data$WEIGHTS
      expect_equal(
        as.vector(with_scores$st %*% weights_rows),
        at_point$gradient[1:ni],
        tolerance = 1e-8,
        info = nm
      )
      expect_equal(
        as.vector(with_scores$sr %*% weights_rows),
        at_point$gradient[-(1:ni)],
        tolerance = 1e-8,
        info = nm
      )
    }
  })
}
