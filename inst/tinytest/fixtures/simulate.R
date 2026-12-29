build_loadings <- function(p, q, struct = "simple") {
  stopifnot(p > 1, q > 0, identical(struct, "simple"))
  p <- as.integer(p)
  q <- as.integer(q)
  per_factor <- p %/% q
  out <- matrix(0, nrow = p, ncol = q)
  for (h in seq_len(q)) {
    start <- per_factor * (h - 1L) + 1L
    end <- if (h < q) per_factor * h else p
    out[start:end, h] <- NA
  }
  out
}

gen_loadings <- function(structure, fixed = NULL, seed = 123, lb = 0, ub = 1) {
  out <- t(structure)
  set.seed(seed)
  out[is.na(out)] <- if (is.null(fixed)) runif(sum(is.na(out)), lb, ub) else
    fixed
  t(out)
}

sim_ordinal_data <- function(
  n,
  loadings,
  thresholds,
  latent_cov,
  seed = 123
) {
  stopifnot(
    n > 0,
    is.matrix(loadings),
    all(is.finite(loadings)),
    nrow(loadings) > ncol(loadings),
    !is.unsorted(thresholds),
    isSymmetric(latent_cov),
    ncol(loadings) == ncol(latent_cov)
  )
  n <- as.integer(n)

  set.seed(seed)

  p <- nrow(loadings)
  error_variance <- diag(1, p, p) -
    diag(diag(loadings %*% latent_cov %*% t(loadings)), p, p)

  ev <- eigen(error_variance, symmetric = TRUE)
  errors <- matrix(rnorm(n * p), nrow = n, byrow = TRUE) %*%
    t(ev$vectors %*% (t(ev$vectors) * sqrt(pmax(ev$values, 0))))
  ev <- eigen(latent_cov, symmetric = TRUE)
  factors <- matrix(rnorm(n * ncol(latent_cov)), nrow = n, byrow = TRUE) %*%
    t(ev$vectors %*% (t(ev$vectors) * sqrt(pmax(ev$values, 0))))

  urv <- factors %*% t(loadings) + errors

  out <- matrix(0, n, p)
  for (i in seq_along(thresholds)) {
    out[urv > thresholds[i]] <- i
  }

  out
}

bfi_sample <- function(items, size, seed = 1) {
  data <- as.data.frame(bfi)
  for (item in items) {
    data[[item]] <- ordered(data[[item]])
  }
  set.seed(seed)
  data[complete.cases(data[, items]), ][sample(2000, size), ]
}
