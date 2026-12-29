source("fixtures/simulate.R", local = TRUE)
source("fixtures/helpers.R", local = TRUE)

bfi_items <- as.matrix(data.frame(lapply(bfi[1:600, 1:6], as.numeric))) - 1
two_factors <- matrix(0, 6, 2)
two_factors[1:3, 1] <- NA
two_factors[4:6, 2] <- NA

#### lavaanpl_data() computes frequencies and validates inputs ####
local({
  data <- lavaan.pl:::lavaanpl_data(bfi_items)
  expect_inherits(data, "lavaanpl_data")
  expect_identical(c(data$n, data$p), dim(bfi_items))
  expect_equal(unname(data$cat), rep(6, 6))
  expect_equal(data$freq[[1]], lavaan.pl:::cpp_pairs_freq(bfi_items, data$cat))
  expect_stdout(print(data), "<lavaanpl_data>")
  expect_error(lavaan.pl:::lavaanpl_data(bfi_items, missing = "complete"))

  neg_items <- bfi_items
  neg_items[1, 1] <- -1
  expect_error(
    lavaan.pl:::lavaanpl_data(neg_items),
    "non-negative integers"
  )
})

#### lavaanpl_data() handles listwise deletion and available.cases counts ####
local({
  items_missing <- bfi_items
  set.seed(4)
  items_missing[sample(length(items_missing), 150)] <- NA
  expect_message(
    data_lw <- lavaan.pl:::lavaanpl_data(items_missing),
    "incomplete observations removed"
  )
  expect_equal(data_lw$n, sum(stats::complete.cases(items_missing)))

  data_ac <- lavaan.pl:::lavaanpl_data(
    items_missing,
    missing = "available.cases"
  )
  missing_per_row <- rowSums(is.na(items_missing))
  expect_equal(
    sum(unlist(data_ac$ufreq)),
    sum(missing_per_row * (ncol(items_missing) - missing_per_row))
  )
})

#### lavaanpl_data() normalises weights and numbers clusters within groups ####
local({
  group <- rep(1:2, c(250, nrow(bfi_items) - 250))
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

  grp2 <- rep(1:2, each = 100)
  clusters <- rep(1:10, length.out = 200)
  data_cl <- lavaan.pl:::lavaanpl_data(
    bfi_items[1:200, ],
    cluster = clusters,
    group = grp2
  )
  expect_equal(length(unique(data_cl$cluster)), 20)
  expect_error(
    lavaan.pl:::lavaanpl_data(
      bfi_items[1:200, ],
      cluster = rep(1:2, each = 100),
      group = grp2
    ),
    "two clusters"
  )
})

#### lavaanpl_model() and lavaanpl_groups() build and validate specifications ####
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

  markers <- replace(two_factors, cbind(c(1, 4), 1:2), 1)
  m_marker <- lavaan.pl:::lavaanpl_model(markers, psi = matrix(NA, 2, 2))
  expect_identical(m_marker$lambda, markers)
  expect_true(all(is.na(diag(m_marker$psi))))
})

#### lavaanpl_model() and lincon() reject inconsistent structures ####
local({
  three_factors <- build_loadings(9, 3, "simple")
  rescov <- matrix(0, 9, 9)
  rescov[1, 2] <- rescov[2, 1] <- NA
  expect_bad_model <- function(..., pattern = ".*") {
    expect_error(lavaan.pl:::lavaanpl_model(...), pattern)
  }

  expect_bad_model(three_factors, latcov = "orthogonal")
  expect_bad_model(three_factors, beta = diag(3), pattern = "diagonal")
  expect_bad_model(
    three_factors,
    theta = replace(rescov, 2, 0.2),
    pattern = "symmetric"
  )
  expect_bad_model(
    two_factors,
    delta = rep(1, 6),
    parameterization = "theta",
    pattern = "delta"
  )
  expect_bad_model(two_factors, psi = diag(c(0, 1)), pattern = "positive")
  expect_bad_model(
    two_factors,
    psi = matrix(c(1, 0.2, 0.2, 1), 2, 2),
    latcov = "lkj",
    pattern = "direct"
  )
  expect_bad_model(
    two_factors,
    beta = matrix(c(0, 1, 1, 0), 2, 2),
    pattern = "invertible"
  )
  expect_bad_model(
    two_factors,
    theta = diag(NA, 6),
    parameterization = "delta",
    pattern = "theta"
  )
  expect_bad_model(
    two_factors,
    theta = diag(-1, 6),
    parameterization = "theta",
    pattern = "negative"
  )
  expect_bad_model(
    two_factors,
    delta = c(0, rep(1, 5)),
    parameterization = "delta",
    pattern = "positive"
  )

  m_bad_con <- lavaan.pl:::lavaanpl_groups(
    list(lavaan.pl:::lavaanpl_model(two_factors)),
    list(A = matrix(1, 1, 2), b = 0)
  )
  expect_error(lavaan.pl:::lincon(m_bad_con, 12L), "one column per parameter")
  m_bad_tau <- lavaan.pl:::lavaanpl_groups(list(
    lavaan.pl:::lavaanpl_model(two_factors, tau = c(0, 1))
  ))
  expect_error(lavaan.pl:::lincon(m_bad_tau, 12L), "one element per threshold")
})

#### cpp_pairs_freq(), row_keys(), and with_rcpp_threads() low-level utilities ####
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

  expect_equal(
    lavaan.pl:::row_keys(cbind(sep = 1:2, collapse = 3:4)),
    c("1 3", "2 4")
  )

  prev_threads <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = NA)
  on.exit(
    if (is.na(prev_threads)) {
      Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS")
    } else {
      Sys.setenv(RCPP_PARALLEL_NUM_THREADS = prev_threads)
    },
    add = TRUE
  )
  Sys.unsetenv("RCPP_PARALLEL_NUM_THREADS")
  lavaan.pl:::with_rcpp_threads(1L, NULL)
  expect_identical(Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = ""), "")

  Sys.setenv(RCPP_PARALLEL_NUM_THREADS = "2")
  lavaan.pl:::with_rcpp_threads(1L, NULL)
  expect_identical(Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = ""), "2")
  expect_error(lavaan.pl:::with_rcpp_threads(1L, stop("boom")), "boom")
  expect_identical(Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = ""), "2")
})
