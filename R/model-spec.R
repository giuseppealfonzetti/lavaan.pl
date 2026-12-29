# Factor model specification for pairwise likelihood estimation.
# Matrices mark free entries with NA and fixed entries with numeric values.
# @param lambda Loadings, p x q.
# @param psi Latent covariances, q x q.
# @param beta Latent regressions, q x q.
# @param theta Residual covariances, p x p.
# @param nu Item intercepts.
# @param alpha Latent means.
# @param delta Item scales (delta parameterization).
# @param tau Thresholds.
# @param gamma Covariate effects on latents, q x nx.
# @param kappa Covariate effects on items, p x nx.
# @param implied Per latent, the ordinal item it mirrors, or NA.
# @param latcov Latent correlation parameterization.
# @param parameterization Ordinal scale parameterization.
# @param numeric Which items are numeric.
lavaanpl_model <- function(
  lambda,
  psi = NULL,
  beta = NULL,
  theta = NULL,
  nu = NULL,
  alpha = NULL,
  delta = NULL,
  tau = NULL,
  gamma = NULL,
  kappa = NULL,
  implied = NULL,
  latcov = c("lkj", "direct"),
  parameterization = c("delta", "theta"),
  numeric = NULL
) {
  latcov <- match.arg(latcov)
  parameterization <- match.arg(parameterization)
  stopifnot(is.matrix(lambda))
  p <- nrow(lambda)
  q <- ncol(lambda)
  if (is.null(numeric)) numeric <- rep(FALSE, p)
  stopifnot(is.logical(numeric), length(numeric) == p, !anyNA(numeric))
  # items with a residual variance instead of a scale
  rsd <- parameterization == "theta" | numeric
  if (!is.null(delta) && parameterization == "theta") {
    cli_abort(
      c(
        "{.arg delta} requires {.code parameterization = \"delta\"}.",
        "i" = "Set the residual variances in the diagonal of {.arg theta}."
      ),
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  # defaults
  if (is.null(psi)) {
    psi <- matrix(NA, q, q)
    diag(psi) <- 1
  }
  if (is.null(beta)) beta <- matrix(0, q, q)
  if (is.null(theta)) theta <- diag(ifelse(numeric, NA, 1), p)
  if (is.null(nu)) nu <- ifelse(numeric, NA, 0)
  if (is.null(alpha)) alpha <- rep(0, q)
  if (is.null(delta)) delta <- rep(1, p)
  nx <- max(0, ncol(gamma), ncol(kappa))
  if (is.null(gamma)) gamma <- matrix(0, q, nx)
  if (is.null(kappa)) kappa <- matrix(0, p, nx)
  stopifnot(
    is.matrix(psi),
    dim(psi) == q,
    is.matrix(beta),
    dim(beta) == q,
    is.matrix(theta),
    dim(theta) == p,
    is.matrix(gamma),
    dim(gamma) == c(q, nx),
    is.matrix(kappa),
    dim(kappa) == c(p, nx),
    length(nu) == p,
    length(alpha) == q,
    length(delta) == p,
    !is.infinite(c(
      lambda,
      psi,
      beta,
      theta,
      nu,
      alpha,
      delta,
      tau,
      gamma,
      kappa
    ))
  )
  # covariance checks
  for (M in list(psi = psi, theta = theta)) {
    if (!identical(is.na(M), t(is.na(M))) || !isSymmetric(unname(M))) {
      cli_abort(
        "{.arg psi} and {.arg theta} must be symmetric.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
  }
  if (any(diag(psi) <= 0, na.rm = TRUE)) {
    cli_abort(
      "Fixed latent variances must be positive.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (is.null(implied)) implied <- rep(NA, q)
  stopifnot(length(implied) == q)
  # implied latents need one fixed loading on an ordinal delta item
  for (h in which(!is.na(implied))) {
    j <- implied[h]
    if (
      rsd[j] ||
        !identical(which(is.na(lambda[j, ]) | lambda[j, ] != 0), h) ||
        is.na(lambda[j, h])
    ) {
      cli_abort(
        "{.arg implied} items must be ordinal, with {.code parameterization = \"delta\"} and a single fixed loading on their latent variable.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
  }
  diag(psi)[!is.na(implied)] <- 1
  # resolve latcov
  if (all(psi[upper.tri(psi)] %in% 0)) {
    latcov <- "none"
  } else if (latcov == "lkj" && !all(is.na(psi[upper.tri(psi)]))) {
    cli_abort(
      "Fixed latent covariances require {.code latcov = \"direct\"}.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (latcov == "lkj" && !all(is.na(implied))) latcov <- "direct"
  # regression and residual checks
  if (any(is.na(diag(beta)) | diag(beta) != 0)) {
    cli_abort(
      "The diagonal of {.arg beta} must be zero.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (!anyNA(beta) && abs(det(diag(q) - beta)) < 1e-8) {
    cli_abort(
      "{.code diag(q) - beta} must be invertible.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (anyNA(diag(theta)[!rsd])) {
    cli_abort(
      "Free residual variances require {.code parameterization = \"theta\"}.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (any(diag(theta)[rsd] < 0, na.rm = TRUE)) {
    cli_abort(
      "Residual variances cannot be negative.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (any(delta[!rsd] <= 0, na.rm = TRUE)) {
    cli_abort(
      "{.arg delta} must be positive.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  # unused scale slots fixed
  diag(theta)[!rsd] <- 0
  delta[rsd] <- 1
  storage.mode(lambda) <- storage.mode(psi) <- storage.mode(
    beta
  ) <- storage.mode(theta) <- "double"
  storage.mode(gamma) <- storage.mode(kappa) <- "double"
  out <- list(
    lambda = lambda,
    psi = psi,
    beta = beta,
    theta = theta,
    nu = as.numeric(nu),
    alpha = as.numeric(alpha),
    delta = as.numeric(delta),
    tau = if (!is.null(tau)) as.numeric(tau),
    gamma = gamma,
    kappa = kappa,
    latcov = latcov,
    parameterization = parameterization,
    numeric = numeric,
    rsd = rsd,
    implied = as.integer(implied),
    p = p,
    q = q
  )
  class(out) <- "lavaanpl_model"
  out
}

# Multigroup factor model wrapper (`lavaanpl_groups`) with optional
# linear equality constraints.
# @param models List of `lavaanpl_model`, one per group.
# @param constraints List `A`, `b` for A theta = b on the stacked parameters.
lavaanpl_groups <- function(models, constraints = NULL) {
  stopifnot(
    is.list(models),
    length(models) > 0,
    all(vapply(models, inherits, logical(1), "lavaanpl_model")),
    length(unique(vapply(models, function(x) x$p, numeric(1)))) == 1
  )
  if (!is.null(constraints)) {
    stopifnot(
      is.list(constraints),
      is.matrix(constraints$A),
      is.numeric(constraints$A),
      all(is.finite(constraints$A)),
      is.numeric(constraints$b),
      length(constraints$b) == nrow(constraints$A),
      all(is.finite(constraints$b))
    )
  }
  out <- list(
    models = models,
    constraints = constraints,
    p = models[[1]]$p,
    ngroups = length(models)
  )
  class(out) <- "lavaanpl_groups"
  out
}

#' @exportS3Method print lavaanpl_model
print.lavaanpl_model <- function(x, ...) {
  cat(
    "<lavaanpl_model>",
    x$p,
    "items,",
    x$q,
    "latent variables\n",
    " Free loadings:",
    sum(is.na(x$lambda)),
    "\n",
    " Latent correlations:",
    if (x$q == 1) {
      "none"
    } else if (x$latcov == "none") {
      "fixed to zero"
    } else if (x$latcov == "direct") {
      "direct"
    } else {
      "LKJ"
    },
    "\n",
    " Latent variances:",
    if (anyNA(diag(x$psi))) "free" else "fixed",
    "\n",
    " Free regressions:",
    sum(is.na(x$beta)),
    "\n",
    " Free residual covariances:",
    sum(is.na(x$theta[upper.tri(x$theta)])),
    "\n",
    " Parameterization:",
    x$parameterization,
    "\n",
    " Free intercepts, latent means, scales:",
    sum(is.na(x$nu)),
    sum(is.na(x$alpha)),
    sum(is.na(item_scales(x))),
    "\n",
    " Free effects of covariates:",
    sum(is.na(x$gamma)) + sum(is.na(x$kappa)),
    "\n"
  )
  invisible(x)
}
