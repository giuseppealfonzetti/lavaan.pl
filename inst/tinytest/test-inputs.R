source("fixtures/simulate.R")
#### Data and models ####
bfi_items <- as.matrix(data.frame(lapply(bfi[, 1:6], as.numeric))) - 1
two_factors <- matrix(0, 6, 2)
two_factors[1:3, 1] <- NA
two_factors[4:6, 2] <- NA

#### Control constructors return classed lists with defaults ####
local({
  ucminf_control <- lavaanpl_control("QN")
  sa_control <- lavaanpl_control("SA")
  expect_inherits(ucminf_control, "lavaanpl_qn_control")
  expect_inherits(sa_control, "lavaanpl_sa_control")
  expect_equal(
    unclass(ucminf_control),
    list(grtol = 1e-6, xtol = 1e-12, stepmax = 1, maxeval = 500L)
  )
  expect_null(sa_control$burn_iterations)
  expect_null(sa_control$average_iterations)
  expect_identical(sa_control$tol, 0.75)
  expect_identical(sa_control$alpha, 0.2)
  expect_identical(sa_control$sqn_memory, 10L)
  expect_null(sa_control$fisher_damping)
  saqn_control <- lavaanpl_control("SA-QN")
  expect_identical(saqn_control$fisher_damping, 1e-4)
  expect_null(saqn_control$average_iterations)
  expect_null(saqn_control$tol)
  expect_null(saqn_control$decay)
})

#### Control constructors validate their arguments ####
local({
  expect_error(lavaanpl_control("QN", maxeval = 0))
  expect_error(lavaanpl_control("QN", grtol = -1))
  expect_error(lavaanpl_control("SA-QN", fisher_damping = 0))
  expect_error(lavaanpl_control("SA-QN", sqn_memory = -1))
  expect_error(lavaanpl_control("SA", average_iterations = 0))
  expect_error(lavaanpl_control("SA", tol = 0))
  expect_error(lavaanpl_control("SA", fisher_damping = 1e-4), "unused argument")
  expect_error(lavaanpl_control("SA-QN", tol = 1), "unused argument")
  expect_error(lavaanpl_control("SA-QN", average_iterations = 10), "unused argument")
  expect_error(lavaanpl_control(maxeval = 0))
  expect_error(lavaanpl_control("SA-QN", alpha = 0))
  expect_error(lavaanpl_control("SA", alpha = 1))
  expect_error(lavaanpl_control("SA", alpha = 1.5))
  expect_error(lavaanpl_control("SA", alpha = NA))
  expect_error(lavaanpl_control("SA", pairs_per_iteration = 1.5))
  expect_error(lavaanpl_control("SA", pairs_per_iteration = 1e10))
  expect_error(lavaanpl_control("SA", burn_iterations = 10.5))
  expect_error(lavaanpl_control("SA", burn_iterations = 1e10))
  expect_error(lavaanpl_control("SA", average_iterations = 10.5))
  expect_error(lavaanpl_control("SA", average_iterations = 1e10))
  expect_error(lavaanpl_control("SA", seed = -1))
  expect_error(lavaanpl_control("SA", seed = 1e10))
  expect_error(lavaanpl_control("SA", sqn_memory = 1.5))
  expect_error(lavaanpl_control("SA", decay = 0.5))
  expect_error(lavaanpl_control("SA", decay = 1.0))
  expect_error(lavaanpl_control("SA", tol = NA))
  expect_error(lavaanpl_control("SA", tol = Inf))
  expect_error(lavaanpl_control("QN", maxeval = 10.5))
  expect_error(lavaanpl_control("QN", maxeval = 1e10))
  expect_error(lavaanpl_control("SA-QN", nstarts = 0))
  expect_error(lavaanpl_control("SA-QN", nstarts = 1.5))
  expect_error(lavaanpl_control("SA-QN", nstarts = 1e10))
  expect_identical(lavaanpl_control("SA-QN", nstarts = 2)$nstarts, 2L)
  expect_error(lavaanpl_control("SA-QN", full_fisher = NA), "full_fisher")
  expect_false(lavaanpl_control("SA-QN", full_fisher = FALSE)$full_fisher)
  expect_identical(lavaan.pl:::control_method(lavaanpl_control()), "QN")
  expect_error(lavaanpl_control("SA", decay = 0.4))
  expect_identical(lavaanpl_control("SA")$decay, 0.51)
  expect_error(lavaanpl_control("SA", gain = "hessian"), "unused argument")
  expect_error(lavaanpl_control("SA", burn_iterations = 0))
  expect_identical(lavaanpl_control("SA", burn_iterations = 60)$burn_iterations, 60L)
  expect_identical(lavaanpl_control("SA", average_iterations = 80)$average_iterations, 80L)
  expect_identical(lavaanpl_control("SA-QN", sqn_memory = 5)$sqn_memory, 5L)
  expect_identical(lavaanpl_control("SA")$alpha, 0.2)
  for (method in c("SA-QN", "SA", "QN"))
    expect_identical(
      lavaan.pl:::control_method(lavaanpl_control(method)),
      method
    )
  expect_error(lavaanpl_control("nope"))
  expect_error(lavaanpl_control("QN", average_iterations = 5), "unused argument")
})

#### lavaan.pl:::lavaanpl_data() computes the frequencies and validates the data ####
local({
  data <- lavaan.pl:::lavaanpl_data(bfi_items)
  expect_inherits(data, "lavaanpl_data")
  expect_identical(c(data$n, data$p), dim(bfi_items))
  expect_equal(unname(data$cat), rep(6, 6))
  expect_equal(data$freq[[1]], lavaan.pl:::cpp_pairs_freq(bfi_items, data$cat))
  expect_stdout(print(data), "<lavaanpl_data>")
  expect_error(lavaan.pl:::lavaanpl_data(bfi_items, missing = "complete"))
})

#### lavaan.pl:::lavaanpl_data() drops incomplete rows under listwise deletion ####
local({
  items_missing <- bfi_items
  set.seed(4)
  items_missing[sample(length(items_missing), 150)] <- NA
  expect_message(
    data <- lavaan.pl:::lavaanpl_data(items_missing),
    "incomplete observations removed"
  )
  expect_equal(data$n, sum(stats::complete.cases(items_missing)))
})

#### lavaan.pl:::lavaanpl_data() counts one univariate term per missing and observed item pair ####
local({
  items_missing <- bfi_items
  set.seed(4)
  items_missing[sample(length(items_missing), 150)] <- NA
  data <- lavaan.pl:::lavaanpl_data(items_missing, missing = "available.cases")
  missing_per_row <- rowSums(is.na(items_missing))
  expect_equal(
    sum(unlist(data$ufreq)),
    sum(missing_per_row * (ncol(items_missing) - missing_per_row))
  )
})

#### lavaan.pl:::lavaanpl_data() normalises the weights within groups ####
local({
  group <- rep(1:2, c(1000, nrow(bfi_items) - 1000))
  set.seed(1)
  weights <- runif(nrow(bfi_items), .2, 3)
  within_groups <- lavaan.pl:::lavaanpl_data(
    bfi_items,
    weights = weights,
    group = group,
    weights_normalization = "group"
  )
  total <- lavaan.pl:::lavaanpl_data(
    bfi_items,
    weights = weights,
    group = group
  )
  expect_equal(
    as.vector(tapply(within_groups$weights, group, sum)),
    as.vector(table(group))
  )
  expect_equal(sum(total$weights), nrow(bfi_items))
})

#### lavaan.pl:::lavaanpl_data() numbers clusters within groups ####
local({
  group <- rep(1:2, each = 100)
  clusters <- rep(1:10, length.out = 200)
  data <- lavaan.pl:::lavaanpl_data(
    bfi_items[1:200, ],
    cluster = clusters,
    group = group
  )
  expect_equal(length(unique(data$cluster)), 20)
  expect_error(
    lavaan.pl:::lavaanpl_data(
      bfi_items[1:200, ],
      cluster = rep(1:2, each = 100),
      group = group
    ),
    "two clusters"
  )
})

#### lavaan.pl:::lavaanpl_model() builds the model and validates it ####
local({
  model <- lavaan.pl:::lavaanpl_model(two_factors)
  expect_inherits(model, "lavaanpl_model")
  expect_identical(c(model$p, model$q), c(6L, 2L))
  expect_identical(diag(model$psi), c(1, 1))
  expect_stdout(print(model), "<lavaanpl_model>")
  expect_inherits(
    lavaan.pl:::lavaanpl_model(matrix(NA, 6, 1)),
    "lavaanpl_model"
  )
  expect_inherits(
    lavaan.pl:::lavaanpl_groups(
      list(model),
      list(A = matrix(c(1, -1), 1, 2), b = 0)
    ),
    "lavaanpl_groups"
  )
  expect_error(lavaan.pl:::lavaanpl_groups(
    list(model),
    list(A = matrix(1, 1, 2), b = c(0, 1))
  ))
  expect_error(lavaan.pl:::lavaanpl_groups(
    list(model),
    list(A = 1, b = 0)
  ))
  phantom <- lavaan.pl:::lavaanpl_model(
    cbind(replace(two_factors, 1, 0), c(1, rep(0, 5))),
    implied = c(NA, NA, 1)
  )
  expect_identical(phantom$implied, c(NA, NA, 1L))
  expect_identical(phantom$latcov, "direct")
  expect_error(
    lavaan.pl:::lavaanpl_model(two_factors, implied = c(1, NA)),
    "single fixed loading"
  )
  expect_inherits(
    lavaan.pl:::lavaanpl_model(
      two_factors,
      theta = diag(c(0, rep(1, 5))),
      parameterization = "theta"
    ),
    "lavaanpl_model"
  )
  expect_error(
    lavaan.pl:::lavaanpl_model(
      two_factors,
      theta = diag(-1, 6),
      parameterization = "theta"
    ),
    "negative"
  )
})

#### lavaan.pl:::lavaanpl_model() takes the loadings and latent variances as given, with unit variances by default ####
local({
  markers <- replace(two_factors, cbind(c(1, 4), 1:2), 1)
  model <- lavaan.pl:::lavaanpl_model(markers, psi = matrix(NA, 2, 2))
  expect_identical(model$lambda, markers)
  expect_true(all(is.na(diag(model$psi))))
  expect_identical(diag(lavaan.pl:::lavaanpl_model(two_factors)$psi), c(1, 1))
})

#### lavaan.pl:::lavaanpl_model() rejects inconsistent structures ####
local({
  three_factors <- build_constr_mat(9, 3, "simple")
  residual_covariances <- matrix(0, 9, 9)
  residual_covariances[1, 2] <- residual_covariances[2, 1] <- NA
  expect_error(lavaan.pl:::lavaanpl_model(three_factors, latcov = "orthogonal"))
  expect_error(
    lavaan.pl:::lavaanpl_model(three_factors, beta = diag(3)),
    "diagonal"
  )
  expect_error(
    lavaan.pl:::lavaanpl_model(
      three_factors,
      theta = replace(residual_covariances, 2, 0.2)
    ),
    "symmetric"
  )
})

#### lavaan.pl:::cpp_pairs_freq() counts every pair once and skips missing responses ####
local({
  set.seed(123)
  p <- 10
  n <- 10
  binary <- matrix(as.numeric(rbinom(n * p, 1, .5)), n, p)
  frequencies <- lavaan.pl:::cpp_pairs_freq(binary, rep(2, p))
  pairs_per_row <- p * (p - 1) / 2
  expect_equal(length(frequencies), 4 * pairs_per_row)
  expect_equal(sum(frequencies), n * pairs_per_row)
  binary[1, 1] <- NA
  expect_equal(
    sum(lavaan.pl:::cpp_pairs_freq(binary, rep(2, p))),
    n * pairs_per_row - (p - 1)
  )
  expect_equal(
    sum(lavaan.pl:::cpp_pairs_freq(binary, rep(2, p), WEIGHTS = rep(2, n))),
    2 * (n * pairs_per_row - (p - 1))
  )
})

#### Condition classes never match a class with S3 methods ####
local({
  src_candidates <- c(file.path("..", "..", "R"), file.path(".", "R"))
  src <- src_candidates[dir.exists(src_candidates)][1L]
  if (!is.na(src)) {
    condition_classes <- function(e) {
      if (!is.call(e)) {
        return(character())
      }
      out <- unlist(lapply(as.list(e)[-1L], condition_classes))
      f <- e[[1L]]
      if (
        is.symbol(f) &&
          as.character(f) %in% c("cli_abort", "cli_warn", "cli_inform") &&
          is.character(e$class)
      ) {
        out <- c(out, e$class)
      }
      out
    }
    files <- list.files(src, "[.]R$", full.names = TRUE)
    used <- unique(unlist(lapply(files, function(f) {
      unlist(lapply(parse(f, keep.source = FALSE), condition_classes))
    })))
    expect_true(length(used) > 0L)
    s3_classes <- getNamespaceInfo("lavaan.pl", "S3methods")[, 2]
    expect_identical(intersect(used, s3_classes), character(0))
  }
  err <- tryCatch(get_lavaanpl_internal(1), error = function(e) e)
  expect_inherits(err, "lavaanpl_args")
  expect_silent(capture.output(print(err)))
})

#### Row keys accept columns named like paste() arguments ####
expect_equal(
  lavaan.pl:::row_keys(cbind(sep = 1:2, collapse = 3:4)),
  c("1 3", "2 4")
)
