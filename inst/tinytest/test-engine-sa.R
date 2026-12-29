source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

#### LSAT SA and SA-QN convergence, projected block Fisher, scale tangent, and warnings ####
local({
  lsat_mat <- as.matrix(data.frame(lapply(LSAT, as.numeric))) - 1
  lsat_data <- lavaan.pl:::lavaanpl_data(lsat_mat)
  lsat_mod <- lavaan.pl:::lavaanpl_model(matrix(NA, 5, 1))

  fit_qn <- lavaan.pl:::fit_lavaanpl(lsat_data, lsat_mod)
  expect_identical(fit_qn$method, "QN")

  fit_sa <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    lsat_mod,
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  expect_true(fit_sa$sto_fit$converged)
  expect_true(distance_in_se(fit_sa, fit_qn) < 1)
  expect_true(all(lavaan.pl:::compute_var(fit_sa)$optimisation_noise > 0))

  expect_identical(
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control("SA", pairs_per_iteration = 4)
    )$parameter_vector,
    fit_sa$parameter_vector
  )
  expect_false(identical(
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control("SA", pairs_per_iteration = 4, seed = 7)
    )$parameter_vector,
    fit_sa$parameter_vector
  ))

  fit_fullpair <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    lsat_mod,
    control = lavaanpl_control("SA")
  )
  expect_equal(fit_fullpair$sto_fit$epoch_length, 1)
  expect_equal(
    lavaan.pl:::compute_var(fit_fullpair)$optimisation_noise,
    rep(0, length(fit_fullpair$parameter_vector))
  )

  fit_saqn <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    lsat_mod,
    control = lavaanpl_control("SA-QN", pairs_per_iteration = 4)
  )
  expect_true(fit_saqn$num_fit$converged)
  expect_equal(
    fit_saqn$parameter_vector,
    fit_qn$parameter_vector,
    tolerance = 1e-4
  )
  expect_equal(
    length(
      lavaan.pl:::run_sa(
        fit_saqn$init,
        fit_saqn,
        fit_saqn$lincon,
        lavaanpl_control(
          "SA",
          pairs_per_iteration = 4,
          average_iterations = 20
        ),
        FALSE
      )$invh
    ),
    0
  )

  fit_opt <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    lsat_mod,
    control = lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      burn_iterations = 20
    ),
    start = fit_qn$parameter_vector
  )
  expect_equal(fit_opt$num_fit$path$parameter_vector[[1]], fit_opt$init)
  expect_true(fit_opt$num_fit$converged)
  expect_equal(
    fit_opt$parameter_vector,
    fit_qn$parameter_vector,
    tolerance = 1e-4
  )

  runs <- lapply(5:7, function(seed) {
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control("SA-QN", pairs_per_iteration = 4, seed = seed)
    )
  })
  fit_three <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    lsat_mod,
    control = lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      seed = 5,
      nstarts = 3
    )
  )
  expect_equal(
    fit_three$sto_fit$logl_by_start,
    vapply(runs, pl_val, numeric(1))
  )
  expect_equal(pl_val(fit_three), max(vapply(runs, pl_val, numeric(1))))
  expect_equal(
    fit_three$parameter_vector,
    runs[[which.min(vapply(
      runs,
      function(r) r$num_fit$value,
      numeric(1)
    ))]]$parameter_vector
  )
  expect_identical(length(runs[[1]]$sto_fit$logl_by_start), 1L)

  expect_warning(
    fit_cap <- lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control(
        "SA",
        pairs_per_iteration = 4,
        tol = 1e-6,
        burn_iterations = 20
      )
    ),
    "above.*tol"
  )
  expect_true(fit_cap$sto_fit$batch_means$capped)

  w_lsat <- as.integer(ceiling(1 / fit_sa$sto_fit$eta0))
  res_bu2 <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA",
      pairs_per_iteration = 4,
      burn_units = 2,
      average_iterations = 10
    ),
    FALSE
  )
  expect_identical(res_bu2$burn_iterations, 2L * w_lsat)
  expect_identical(res_bu2$warmup_iterations, 2L * w_lsat)
  expect_identical(res_bu2$sqn_iterations, 0L)

  res_bu6 <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA",
      pairs_per_iteration = 4,
      burn_units = 6,
      average_iterations = 10
    ),
    FALSE
  )
  expect_identical(res_bu6$burn_iterations, 6L * w_lsat)
  expect_identical(res_bu6$warmup_iterations, 3L * w_lsat)
  expect_identical(res_bu6$sqn_iterations, 3L * w_lsat)

  res_bu_override <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA",
      pairs_per_iteration = 4,
      burn_units = 6,
      burn_iterations = 12,
      average_iterations = 10
    ),
    FALSE
  )
  expect_identical(res_bu_override$burn_iterations, 12L)

  res_saqn_auto <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control("SA-QN", pairs_per_iteration = 4, full_fisher = FALSE),
    FALSE
  )
  expect_identical(res_saqn_auto$burn_iterations, 6L * w_lsat)
  expect_true(is.na(res_saqn_auto$batch_means$tol))
  res_saqn_bu10 <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      burn_units = 10,
      full_fisher = FALSE
    ),
    FALSE
  )
  expect_identical(res_saqn_bu10$burn_iterations, 10L * w_lsat)
  expect_identical(res_saqn_bu10$warmup_iterations, 5L * w_lsat)
  expect_identical(res_saqn_bu10$sqn_iterations, 5L * w_lsat)

  expect_warning(
    fit_avg_cap <- lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control(
        "SA",
        pairs_per_iteration = 4,
        max_average_units = 2
      )
    ),
    "before enough\\s+batch-means batches",
    class = "lavaanpl_convergence"
  )
  expect_true(fit_avg_cap$sto_fit$batch_means$capped)
  expect_identical(fit_avg_cap$sto_fit$averaged, 2L * w_lsat)

  res_avg_override <- lavaan.pl:::run_sa(
    fit_qn$init,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA",
      pairs_per_iteration = 4,
      max_average_units = 2,
      average_iterations = 15
    ),
    FALSE
  )
  expect_identical(res_avg_override$averaged, 15L)
  expect_true(res_avg_override$batch_means$fixed)
  expect_false(res_avg_override$batch_means$capped)

  lsat_blocks <- lavaan.pl:::parameter_blocks(lsat_mod, lsat_data$nthr)
  start_shifted <- replace(
    fit_qn$parameter_vector,
    lsat_blocks == "tau",
    fit_qn$parameter_vector[lsat_blocks == "tau"] + 0.5
  )
  res_step_tiny <- lavaan.pl:::run_sa(
    start_shifted,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      burn_iterations = 10,
      max_burn_step = 1e-4,
      full_fisher = FALSE
    ),
    FALSE
  )
  res_step_default <- lavaan.pl:::run_sa(
    start_shifted,
    fit_qn,
    fit_qn$lincon,
    lavaanpl_control(
      "SA-QN",
      pairs_per_iteration = 4,
      burn_iterations = 10,
      max_burn_step = 1,
      full_fisher = FALSE
    ),
    FALSE
  )
  expect_true(
    max(abs(res_step_tiny$parameter_vector - start_shifted)) <=
      10 * 1e-4 + 1e-12
  )
  expect_true(
    max(abs(res_step_default$parameter_vector - start_shifted)) >
      10 * max(abs(res_step_tiny$parameter_vector - start_shifted))
  )

  first_lambda <- which(
    lavaan.pl:::parameter_blocks(lsat_mod, lsat_data$nthr) == "lambda"
  )[1L]
  expect_error(
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control("SA", pairs_per_iteration = 4),
      start = replace(fit_qn$parameter_vector, first_lambda, 5)
    ),
    "outside the parameter space"
  )
  expect_error(
    lavaan.pl:::cpp_sa(
      START = fit_qn$init[fit_qn$lincon$free_idx],
      K = matrix(0, 0, 0),
      C = fit_qn$lincon$c,
      MODEL = fit_qn$model$models,
      DATA = fit_qn$cpp_inputs,
      CONFIG = list()
    ),
    "Missing required SA configuration entry"
  )
  expect_error(
    lavaan.pl:::cpp_sa(
      START = fit_qn$init[fit_qn$lincon$free_idx],
      K = matrix(0, 0, 0),
      C = fit_qn$lincon$c,
      MODEL = fit_qn$model$models,
      DATA = fit_qn$cpp_inputs,
      CONFIG = list(pairs_per_iteration = NULL)
    ),
    "Missing required SA configuration entry"
  )

  nms <- lavaan.pl:::parameter_names(lsat_data, lsat_mod)
  A_eq <- matrix(0, 1, length(nms))
  A_eq[1, match(c("lambda[1,1]", "lambda[2,1]"), nms)] <- c(1, -1)
  mod_con <- lavaan.pl:::lavaanpl_groups(
    list(lsat_mod),
    list(A = A_eq, b = 0)
  )
  lc_con <- lavaan.pl:::lincon(mod_con, lsat_data$nthr)
  start_con <- lavaan.pl:::expand_free_vector(
    lc_con,
    fit_qn$init[lc_con$free_idx]
  )
  ctrl_blk <- lavaanpl_control(
    "SA-QN",
    burn_iterations = 1,
    sqn_memory = 0,
    full_fisher = FALSE
  )
  res_u <- lavaan.pl:::run_sa(start_con, fit_qn, fit_qn$lincon, ctrl_blk, FALSE)
  res_c <- lavaan.pl:::run_sa(
    start_con,
    list(model = mod_con, cpp_inputs = fit_qn$cpp_inputs),
    lc_con,
    ctrl_blk,
    FALSE
  )
  expect_identical(res_c$gain, "block_fisher")
  expect_equal(
    res_c$naive_se,
    sqrt(diag(res_c$invh) / lsat_data$n),
    tolerance = 1e-12
  )
  F_blk_damped <- solve(res_u$invh)
  F_blk <- F_blk_damped
  diag(F_blk) <- diag(F_blk_damped) / (1 + 1e-4)
  F_proj <- crossprod(lc_con$K, F_blk %*% lc_con$K)
  diag(F_proj) <- diag(F_proj) + 1e-4 * pmax(diag(F_proj), 1e-6)
  expect_equal(res_c$invh, solve(F_proj), tolerance = 1e-10)

  m_marker <- lavaan.pl:::lavaanpl_model(
    replace(matrix(NA, 5, 1), 1, 1),
    psi = matrix(NA)
  )
  fit_mk <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    m_marker,
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  expect_true(fit_mk$sto_fit$pinned_pairs >= 1L)
  nms_mk <- lavaan.pl:::parameter_names(lsat_data, m_marker)
  A_viol <- matrix(0, 1, length(nms_mk))
  A_viol[1, match(c("lambda[2,1]", "lambda[3,1]"), nms_mk)] <- c(1, 1)
  m_viol <- lavaan.pl:::lavaanpl_groups(
    list(m_marker),
    list(A = A_viol, b = 2)
  )
  fit_viol <- lavaan.pl:::fit_lavaanpl(
    lsat_data,
    m_viol,
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  expect_identical(fit_viol$sto_fit$pinned_pairs, 0L)
  expect_true(fit_viol$sto_fit$converged)

  expect_warning(
    lavaan.pl:::fit_lavaanpl(
      lsat_data,
      lsat_mod,
      control = lavaanpl_control(
        "SA-QN",
        pairs_per_iteration = 4,
        nstarts = 3,
        maxeval = 2
      )
    ),
    "burn-in seeds led to pairwise log-likelihoods",
    strict = TRUE
  )

  fit_pub <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    control = lavaanpl_control("SA", pairs_per_iteration = 4)
  )
  template <- lavaan::cfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    estimator = "PML",
    se = "robust.huber.white",
    information = "observed",
    test = "none",
    do.fit = FALSE
  )
  without_noise <- lavaan.pl:::create_lav_from_lavaanpl(
    get_lavaanpl_internal(fit_pub),
    modifyList(get_lavaanpl_internal(fit_pub, "vars"), list(noise = NULL)),
    template
  )
  expect_true(lavInspect(fit_pub, "converged"))
  expect_true(all(is.finite(parameterEstimates(fit_pub)$se)))
  expect_true(all(diag(vcov(fit_pub)) >= diag(vcov(without_noise))))
  expect_true(any(diag(vcov(fit_pub)) > diag(vcov(without_noise))))
  expect_equal(
    lavInspect(fit_pub, "inverted.information.observed"),
    lavInspect(without_noise, "inverted.information.observed")
  )

  fit_lsat_m0 <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = FALSE,
    test = "none",
    control = lavaanpl_control("SA", sqn_memory = 0)
  )
  expect_true(lavInspect(fit_lsat_m0, "converged"))

  mg_dat <- as.data.frame(LSAT)
  mg_dat$g <- rep(1:2, length.out = nrow(mg_dat))
  fit_mg_sa <- pmlcfa(
    lsat_model,
    mg_dat,
    group = "g",
    group.equal = "loadings",
    std.lv = FALSE,
    test = "none",
    control = lavaanpl_control("SA")
  )
  fit_mg_qn <- pmlcfa(
    lsat_model,
    mg_dat,
    group = "g",
    group.equal = "loadings",
    std.lv = FALSE,
    test = "none",
    control = lavaanpl_control("QN")
  )
  int_mg_sa <- get_lavaanpl_internal(fit_mg_sa)
  expect_true(int_mg_sa$sto_fit$converged)
  expect_true(int_mg_sa$sto_fit$pinned_pairs >= 1L)
  expect_true(distance_in_se(int_mg_sa, get_lavaanpl_internal(fit_mg_qn)) < 1)

  fit_rasch_sa <- pmlcfa(
    "f =~ 1*y1 + 1*y2 + 1*y3 + 1*y4 + 1*y5",
    as.data.frame(LSAT),
    std.lv = FALSE,
    test = "none",
    control = lavaanpl_control("SA")
  )
  int_rasch <- get_lavaanpl_internal(fit_rasch_sa)
  expect_identical(int_rasch$sto_fit$min_support, 4L)
  expect_true(int_rasch$sto_fit$converged)

  lsat_tpl <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, do.fit = FALSE)
  lsat_bad <- coef(lsat_tpl)
  lsat_bad[grepl("\\|", names(lsat_bad))] <-
    lsat_bad[grepl("\\|", names(lsat_bad))] + 0.25
  expect_warning(
    fit_lsat_bad <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      test = "none",
      start = lsat_bad,
      control = lavaanpl_control(
        "SA",
        alpha = 1e-4,
        burn_iterations = 4,
        average_iterations = 4
      )
    ),
    "pair-sampling noise",
    class = "lavaanpl_convergence"
  )
  expect_false(lavInspect(fit_lsat_bad, "converged"))

  fit_lsat_nd <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    test = "none",
    estimator.args = list(ncores = 1, computevar_numderiv = TRUE),
    control = lavaanpl_control("SA")
  )
  expect_true(lavInspect(fit_lsat_nd, "converged"))
  fit_lsat_upd <- stats::update(
    fit_lsat_nd,
    control = lavaanpl_control("SA", decay = 0.7)
  )
  expect_true(lavInspect(fit_lsat_upd, "converged"))
})

#### 40-item SA and SA-QN accuracy, noise formula, constraints, and multi-seed calibration ####
if (at_home()) {
  p <- 40
  q <- 4
  n <- 1000
  loadings_structure <- build_loadings(p, q, "simple")
  loadings_markers <- replace(
    loadings_structure,
    cbind(seq(1, p, p / q), 1:q),
    1
  )
  latent_correlations <- matrix(.3, q, q)
  diag(latent_correlations) <- 1
  items <- sim_ordinal_data(
    n,
    gen_loadings(loadings_structure, seed = 1, lb = .4, ub = .8),
    c(-1.2, 0, 1.2),
    latent_correlations,
    seed = 2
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

  #### 40-item SA accuracy, three-phase schedule, batch doubling, noise formula, and threads ####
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

    st <- fit_sa$sto_fit
    w <- as.integer(ceiling(1 / st$eta0))
    expect_identical(st$gain, "sqn")
    expect_false(st$fisher_computed)
    expect_true(st$sqn_pairs > 0L)
    expect_equal(st$epoch_length, ceiling(data$pairs / 16))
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

    bm <- st$batch_means
    expect_true(bm$stopped)
    expect_true(bm$batches >= 4L)
    expect_true(bm$batch_size >= 1L)
    expect_true(bm$ratio <= fit_sa$control$tol)
    expect_true(st$averaged >= 16L * w)
    mult <- bm$batch_size / (4L * w)
    expect_true(mult >= 1 && abs(log2(mult) - round(log2(mult))) < 1e-12)

    fit_tight <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", tol = 0.4)
    )
    expect_true(fit_tight$sto_fit$averaged >= st$averaged)

    fit_diag <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA", sqn_memory = 0, average_iterations = 200)
    )
    expect_true(fit_diag$sto_fit$gain %in% c("block_fisher", "diagonal_fisher"))
    expect_identical(fit_diag$sto_fit$sqn_pairs, 0L)
    expect_identical(fit_diag$sto_fit$pinned_pairs, 0L)

    fit_capped <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control(
        "SA",
        burn_iterations = 80,
        average_iterations = 60
      )
    )
    expect_identical(fit_capped$sto_fit$burn_iterations, 80L)
    expect_identical(fit_capped$sto_fit$averaged, 60L)
    expect_identical(fit_capped$sto_fit$iterations, 140L)
    expect_equal(tail(fit_capped$sto_fit$path$phase, 1), 3)
    expect_true(fit_capped$sto_fit$batch_means$fixed)

    vars <- lavaan.pl:::compute_var(fit_sa)
    expect_true(st$check$done)
    expect_true(st$check$pd)
    expect_identical(vars, fit_sa$vars)
    expect_equal(max(vars$distance), st$check$distance)
    pairs <- data$pairs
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
      inverse_hessian %*% pair_selection %*% inverse_hessian / st$averaged
    )
    expect_true(all(
      eigen(vars$noise, symmetric = TRUE, only.values = TRUE)$values > -1e-12
    ))
    expect_equal(
      vars$optimisation_noise,
      diag(vars$tr_jacob %*% vars$noise %*% t(vars$tr_jacob))
    )
    expect_null(lavaan.pl:::compute_var(fit_pml)$noise)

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
    se_pml <- lavaan.pl:::compute_var(fit_pml)$se
    true_distance <- abs(
      lavaan.pl:::transform_parameters(
        fit_sa$model,
        fit_sa$parameter_vector,
        data$nthr
      ) -
        lavaan.pl:::transform_parameters(
          fit_pml$model,
          fit_pml$parameter_vector,
          data$nthr
        )
    ) /
      se_pml
    expect_true(abs(max(vars$distance) - max(true_distance[se_pml > 0])) < .05)
    expect_false(identical(moved_vars$H, vars$H))
    expect_true(max(lavaan.pl:::compute_var(fit_pml)$distance) < 1e-2)

    fit_sa_2c <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("SA"),
      ncores = 2
    )
    expect_equal(
      fit_sa_2c$parameter_vector,
      fit_sa$parameter_vector,
      tolerance = 1e-12
    )
  })

  #### 40-item linear constraints and SA-QN Fisher preconditioning ####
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
    fit_flat <- lavaan.pl:::fit_lavaanpl(
      data,
      model,
      control = lavaanpl_control("QN"),
      start = burn$parameter_vector
    )
    expect_true(
      fit_saqn$num_fit$info[["neval"]] < fit_flat$num_fit$info[["neval"]]
    )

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
    burn_g <- lavaan.pl:::run_sa(
      fit_gain$init,
      fit_gain,
      fit_gain$lincon,
      gain,
      FALSE
    )
    expect_equal(dim(burn_g$invh), rep(length(fit_gain$lincon$free_idx), 2))
    expect_true(isSymmetric(burn_g$invh))
    expect_silent(chol(burn_g$invh))
    expect_equal(
      burn_g$naive_se,
      sqrt(diag(burn_g$invh) / data$n),
      tolerance = 1e-10
    )
  })

  #### 12-item two-group calibration, direct/structural/theta, available.cases, and misfit ####
  local({
    p12 <- 12
    q12 <- 2
    items12 <- items[, c(1:6, 11:16)]
    struct12 <- build_loadings(p12, q12, "simple")
    data12 <- lavaan.pl:::lavaanpl_data(items12)
    mod12 <- lavaan.pl:::lavaanpl_model(struct12)

    data12_mg <- lavaan.pl:::lavaanpl_data(
      items12,
      group = rep(1:2, each = n / 2)
    )
    mod12_mg <- lavaan.pl:::lavaanpl_groups(list(mod12, mod12))
    optimum <- lavaan.pl:::fit_lavaanpl(
      data12_mg,
      mod12_mg,
      control = lavaanpl_control("QN")
    )$parameter_vector
    trace_ratio <- function(average_iterations) {
      fits <- lapply(1:10, function(seed) {
        suppressWarnings(lavaan.pl:::fit_lavaanpl(
          data12_mg,
          mod12_mg,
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

    reg12 <- matrix(0, q12, q12)
    reg12[2, 1] <- NA
    res12 <- matrix(0, p12, p12)
    res12[1, 2] <- res12[2, 1] <- NA
    other_models <- list(
      direct = lavaan.pl:::lavaanpl_model(struct12, latcov = "direct"),
      structural = lavaan.pl:::lavaanpl_model(
        struct12,
        psi = diag(q12),
        beta = reg12,
        theta = res12
      ),
      theta = lavaan.pl:::lavaanpl_model(struct12, parameterization = "theta")
    )
    for (nm in names(other_models)) {
      other_model <- other_models[[nm]]
      fit_other <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
        data12,
        other_model,
        control = lavaanpl_control("SA")
      ))
      expect_true(fit_other$sto_fit$converged, info = nm)
      expect_true(
        distance_in_se(
          fit_other,
          lavaan.pl:::fit_lavaanpl(
            data12,
            other_model,
            control = lavaanpl_control("QN")
          )
        ) <=
          max(1, 4 * fit_other$sto_fit$check$noise),
        info = nm
      )
    }

    mod12_mixed <- lavaan.pl:::lavaanpl_groups(list(
      lavaan.pl:::lavaanpl_model(struct12),
      lavaan.pl:::lavaanpl_model(struct12, parameterization = "theta")
    ))
    fit_mg <- lavaan.pl:::fit_lavaanpl(
      data12_mg,
      mod12_mixed,
      control = lavaanpl_control("SA")
    )
    expect_true(fit_mg$sto_fit$converged)
    expect_true(
      distance_in_se(
        fit_mg,
        lavaan.pl:::fit_lavaanpl(
          data12_mg,
          mod12_mixed,
          control = lavaanpl_control("QN")
        )
      ) <
        1
    )

    items12_missing <- items12
    set.seed(6)
    for (h in 1:q12) {
      indicators <- which(is.na(struct12[, h]))
      for (j in indicators[-1]) {
        items12_missing[
          runif(n) < c(.1, .25, .25, .5)[items12[, indicators[1]] + 1],
          j
        ] <- NA
      }
    }
    data12_missing <- lavaan.pl:::lavaanpl_data(
      items12_missing,
      missing = "available.cases"
    )
    expect_true(
      distance_in_se(
        lavaan.pl:::fit_lavaanpl(
          data12_missing,
          mod12,
          control = lavaanpl_control("SA")
        ),
        lavaan.pl:::fit_lavaanpl(
          data12_missing,
          mod12,
          control = lavaanpl_control("QN")
        )
      ) <
        1
    )

    misfit <- items12
    set.seed(14)
    misfit[, 1:6] <- pmin(
      pmax(misfit[, 1:6] + sample(-1:1, 6 * n, TRUE, c(.15, .7, .15)), 0),
      3
    )
    misfit[, 7:12] <- pmin(pmax(misfit[, 7:12] + misfit[, 1:6] - 1, 0), 3)
    data_misfit <- lavaan.pl:::lavaanpl_data(misfit)
    noisy <- NULL
    for (seed in 1:8) {
      warned <- FALSE
      fm <- withCallingHandlers(
        lavaan.pl:::fit_lavaanpl(
          data_misfit,
          mod12,
          control = lavaanpl_control(
            "SA",
            seed = seed,
            pairs_per_iteration = 4,
            average_iterations = 80
          )
        ),
        warning = function(w) {
          if (grepl("account for", conditionMessage(w))) {
            warned <<- TRUE
          }
          invokeRestart("muffleWarning")
        }
      )
      if (warned && fm$sto_fit$converged && fm$sto_fit$check$distance > 1) {
        noisy <- fm
        break
      }
    }
    expect_false(is.null(noisy))
  })

  #### Small-model phase lengths, FIFO eviction, saddle point, reversed signs, and far start ####
  local({
    small <- lavaan.pl:::lavaanpl_data(items[, 1:6])
    model_small <- lavaan.pl:::lavaanpl_model(build_loadings(6, 1, "simple"))
    fit_small <- lavaan.pl:::fit_lavaanpl(
      small,
      model_small,
      control = lavaanpl_control("QN")
    )
    start <- fit_small$init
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
    fit_capped <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
      small,
      model_small,
      control = lavaanpl_control(
        "SA",
        burn_iterations = 20,
        average_iterations = 20
      ),
      start = start
    ))
    expect_equal(fit_capped$sto_fit$burn_iterations, 20L)
    expect_equal(fit_capped$sto_fit$averaged, 20L)
    burn_capped <- suppressWarnings(lavaan.pl:::run_sa(
      start,
      fit_small,
      fit_small$lincon,
      lavaanpl_control("SA-QN", burn_iterations = 20),
      FALSE
    ))
    expect_equal(burn_capped$burn_iterations, 20L)
    expect_true(burn_capped$fisher_computed)
    expect_identical(burn_capped$gain, "fisher")
    expect_equal(sum(burn_capped$path$phase == 3), 0)

    w_small <- as.integer(ceiling(1 / fit_default$sto_fit$eta0))
    burn_evict <- lavaan.pl:::run_sa(
      fit_small$init,
      fit_small,
      fit_small$lincon,
      lavaanpl_control(
        "SA-QN",
        burn_iterations = 20L * w_small,
        sqn_memory = 2L,
        full_fisher = FALSE
      ),
      FALSE
    )
    expect_true(burn_evict$sqn_pairs <= 2L)
    expect_true(burn_evict$sqn_accepted > 2L)

    start_zero <- start
    start_zero[
      lavaan.pl:::parameter_blocks(model_small, sum(small$cat - 1)) == "lambda"
    ] <- 0
    expect_warning(
      fit_saddle <- lavaan.pl:::fit_lavaanpl(
        small,
        model_small,
        control = lavaanpl_control("SA"),
        start = start_zero
      ),
      "not positive definite"
    )
    expect_false(fit_saddle$sto_fit$converged)
    expect_false(fit_saddle$sto_fit$check$pd)
    expect_null(fit_saddle$vars)
    expect_error(
      lavaan.pl:::compute_var(fit_saddle),
      "not positive definite"
    )

    reversed <- items[, 1:8]
    reversed[, c(2, 5)] <- max(reversed) - reversed[, c(2, 5)]
    data_reversed <- lavaan.pl:::lavaanpl_data(reversed)
    structure_one <- build_loadings(8, 1, "simple")
    model_rev <- lavaan.pl:::lavaanpl_model(structure_one)
    block <- lavaan.pl:::parameter_blocks(
      model_rev,
      sum(data_reversed$cat - 1)
    )
    fit_exact <- lavaan.pl:::fit_lavaanpl(
      data_reversed,
      model_rev,
      control = lavaanpl_control("QN")
    )
    expect_equal(
      sign(fit_exact$init[block == "lambda"]),
      c(1, -1, 1, 1, -1, 1, 1, 1)
    )
    model_marker <- lavaan.pl:::lavaanpl_model(
      replace(structure_one, 1, 1),
      psi = matrix(NA)
    )
    block_marker <- lavaan.pl:::parameter_blocks(
      model_marker,
      sum(data_reversed$cat - 1)
    )
    start_marker <- suppressWarnings(lavaan.pl:::fit_lavaanpl(
      data_reversed,
      model_marker,
      control = lavaanpl_control("QN", maxeval = 1)
    ))$init
    expect_equal(
      sign(start_marker[block_marker == "lambda"]),
      c(-1, 1, 1, -1, 1, 1, 1)
    )
    expect_true(start_marker[block_marker == "logsd"] > log(.25))
    fit_stochastic <- lavaan.pl:::fit_lavaanpl(
      data_reversed,
      model_rev,
      control = lavaanpl_control("SA")
    )
    expect_true(fit_stochastic$sto_fit$converged)
    expect_equal(
      sign(fit_stochastic$parameter_vector[block == "lambda"]),
      sign(fit_exact$parameter_vector[block == "lambda"])
    )

    small8 <- lavaan.pl:::lavaanpl_data(items[, 1:8])
    model8 <- lavaan.pl:::lavaanpl_model(structure_one)
    far <- lavaan.pl:::fit_lavaanpl(
      small8,
      model8,
      control = lavaanpl_control("QN")
    )$parameter_vector
    thr8 <- lavaan.pl:::parameter_blocks(model8, sum(small8$cat - 1)) == "tau"
    far[thr8] <- far[thr8] + .3
    expect_warning(
      fit_far <- lavaan.pl:::fit_lavaanpl(
        small8,
        model8,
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
}
