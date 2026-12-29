source("fixtures/helpers.R", local = TRUE)

fit_lsat <- pmlcfa(lsat_model, LSAT, std.lv = TRUE)

#### se = "bootstrap" populates boot draws, vcov, summary(), and reproducible draws ####
local({
  set.seed(99)
  seed_before <- .Random.seed
  fit_boot <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "bootstrap",
    bootstrap = 4L,
    iseed = 42L,
    test = "none"
  )
  expect_identical(.Random.seed, seed_before)
  expect_identical(lavInspect(fit_boot, "options")$se, "bootstrap")
  boot_draws <- lavInspect(fit_boot, "boot")
  expect_equal(dim(boot_draws), c(4L, 10L))
  expect_equal(
    unclass(unname(vcov(fit_boot))),
    unname(stats::cov(boot_draws) * 3 / 4),
    tolerance = 1e-12
  )
  expect_true(any(grepl(
    "Bootstrap",
    capture.output(summary(fit_boot)),
    fixed = TRUE
  )))
  pe_boot <- suppressWarnings(parameterEstimates(
    fit_boot,
    boot.ci.type = "perc"
  ))
  expect_true(all(c("ci.lower", "ci.upper") %in% names(pe_boot)))

  fit_boot2 <- pmlcfa(
    lsat_model,
    LSAT,
    std.lv = TRUE,
    se = "bootstrap",
    bootstrap = 4L,
    iseed = 42L,
    test = "none"
  )
  expect_equal(vcov(fit_boot2), vcov(fit_boot))
})

#### bootstrapLavaan() supports snake/dot spellings, FUN = fitMeasures, iseed, and delegation ####
local({
  set.seed(77)
  seed_before <- .Random.seed
  bt <- bootstrapLavaan(
    fit_lsat,
    R = 3L,
    FUN = coef,
    iseed = 42L,
    keep.idx = TRUE
  )
  expect_identical(.Random.seed, seed_before)
  expect_equal(nrow(bt), 3L)
  expect_equal(ncol(bt), length(coef(fit_lsat)))
  expect_true(all(is.finite(bt)))
  expect_equal(dim(attr(bt, "boot.idx")), c(3L, nrow(LSAT)))

  bt_repeat <- bootstrapLavaan(fit_lsat, R = 3L, FUN = coef, iseed = 42L)
  expect_equal(as.numeric(bt), as.numeric(bt_repeat))

  bt_snake <- bootstrapLavaan(
    fit_lsat,
    r = 2L,
    fun = "coef",
    keep_idx = TRUE,
    iseed = 1L
  )
  expect_equal(nrow(bt_snake), 2L)
  expect_false(is.null(attr(bt_snake, "boot.idx")))

  boot_fm <- bootstrapLavaan(
    fit_lsat,
    R = 2L,
    FUN = "fitMeasures",
    fit.measures = c("chisq.scaled", "pl_aic"),
    iseed = 13L
  )
  expect_equal(dim(boot_fm), c(2L, 2L))
  expect_true(all(is.finite(boot_fm[, "chisq.scaled"])))
  expect_true(all(is.finite(boot_fm[, "pl_aic"])))

  fit_lav <- lavaan::cfa(
    "visual =~ x1 + x2 + x3",
    lavaan::HolzingerSwineford1939
  )
  bt_lav <- bootstrapLavaan(fit_lav, R = 2L, iseed = 5L)
  expect_equal(dim(bt_lav), c(2L, length(coef(fit_lav))))

  if (at_home() && requireNamespace("mizu", quietly = TRUE)) {
    bt_mizu <- bootstrapLavaan(
      fit_lsat,
      R = 3L,
      FUN = coef,
      parallel = "mizu",
      ncpus = 2L,
      iseed = 42L
    )
    expect_equal(as.numeric(bt_mizu), as.numeric(bt), tolerance = 1e-6)

    pool <- mizu::mizu_pool(n_workers = 2L)
    on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
    bt_pool <- bootstrapLavaan(
      fit_lsat,
      R = 3L,
      FUN = coef,
      pool = pool,
      iseed = 42L
    )
    expect_equal(as.numeric(bt_pool), as.numeric(bt), tolerance = 1e-6)
  }
})

#### bootstrapLavaan() reconstructs data out of scope (single, multigroup, covariates + weights/clusters) ####
local({
  make_fit <- function() {
    tmp_data <- LSAT[1:400, ]
    tmp_mod <- lsat_model
    pmlcfa(tmp_mod, tmp_data, std.lv = TRUE, se = "none", test = "none")
  }
  boot_out <- bootstrapLavaan(make_fit(), R = 2L, iseed = 11L)
  expect_equal(dim(boot_out), c(2L, 10L))

  make_mg_fit <- function() {
    d_mg <- cbind(LSAT, g = rep(c("a", "b"), length.out = nrow(LSAT)))
    pmlcfa(
      lsat_model,
      d_mg,
      group = "g",
      std.lv = TRUE,
      se = "none",
      test = "none"
    )
  }
  boot_mg <- bootstrapLavaan(make_mg_fit(), R = 2L, iseed = 12L)
  expect_equal(nrow(boot_mg), 2L)

  make_cov_wc_fit <- function() {
    set.seed(3)
    d_full <- LSAT[1:400, ]
    d_full$x1 <- rbinom(400, 1, 0.5)
    d_full$w <- runif(400, 0.5, 2)
    d_full$cl <- rep(1:40, each = 10)
    pmlsem(
      paste(lsat_model, "\neta ~ x1"),
      d_full,
      ordered = paste0("y", 1:5),
      std.lv = TRUE,
      sampling.weights = "w",
      cluster = "cl",
      samplestats = FALSE,
      se = "none",
      test = "none"
    )
  }
  boot_wc <- bootstrapLavaan(make_cov_wc_fit(), R = 2L, iseed = 14L)
  expect_equal(dim(boot_wc), c(2L, 11L))
  expect_true(all(is.finite(boot_wc)))
})

#### bootstrapLavaan() and se = "bootstrap" validate arguments and handle failures ####
local({
  bad_calls <- list(
    list(args = list(R = 2L, r = 2L), cls = "lavaanpl_args"),
    list(args = list(FUN = coef, fun = coef, R = 2L), cls = "lavaanpl_args"),
    list(
      args = list(keep.idx = TRUE, keep_idx = TRUE, R = 2L),
      cls = "lavaanpl_args"
    ),
    list(
      args = list(R = 2L, type = "bollen.stine"),
      pat = "ordinary",
      cls = "lavaanpl_bootstrap"
    ),
    list(args = list(R = 0L), pat = "positive integer", cls = "lavaanpl_args"),
    list(args = list(R = NA), pat = "positive integer", cls = "lavaanpl_args"),
    list(
      args = list(R = 2L, FUN = function(x) stop("boom")),
      pat = "All bootstrap replications failed",
      cls = "lavaanpl_bootstrap"
    )
  )
  for (case in bad_calls) {
    expect_error(
      do.call(bootstrapLavaan, c(list(fit_lsat), case$args)),
      if (is.null(case$pat)) ".*" else case$pat,
      class = case$cls
    )
  }

  for (bad_b in list(1L, NA)) {
    expect_error(
      pmlcfa(
        lsat_model,
        LSAT,
        std.lv = TRUE,
        se = "bootstrap",
        bootstrap = bad_b,
        test = "none"
      ),
      "integer >= 2",
      class = "lavaanpl_args"
    )
  }

  d_rare <- cbind(LSAT[1:120, ], g = rep(c("a", "b"), each = 60))
  d_rare$y1 <- ordered(c(
    rep(0:2, length.out = 60),
    2L,
    as.integer(d_rare$y1[62:120]) - 1L
  ))
  expect_error(
    suppressWarnings(pmlcfa(
      lsat_model,
      d_rare,
      group = "g",
      std.lv = TRUE,
      se = "bootstrap",
      bootstrap = 2L,
      iseed = 3L,
      test = "none",
      samplestats = FALSE
    )),
    "At least two successful bootstrap replications",
    class = "lavaanpl_bootstrap"
  )
})
