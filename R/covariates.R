# Standardise observed covariates for numerical stability during optimisation.
# @param fit Internal fit, before optimisation.
standardise_covariates <- function(fit) {
  data <- fit$data
  model <- fit$model
  raw <- list(
    model = model,
    cpp_inputs = fit$cpp_inputs,
    to = identity,
    from = identity
  )
  if (ncol(data$X) == 0) {
    return(raw)
  }
  models <- model$models
  if (!any(vapply(models, function(x) ncol(x$gamma) > 0, logical(1)))) {
    return(raw)
  }
  centre <- colMeans(data$X)
  spread <- apply(data$X, 2, stats::sd)
  spread[spread == 0] <- 1
  block <- parameter_blocks(model, data$nthr)
  touched <- block %in%
    c("tau", "gamma", "kappa") |
    (block == "nu" & any(data$numeric))
  fixed_nu <- any(vapply(
    models,
    function(x) any(!is.na(x$nu[x$numeric])),
    logical(1)
  ))
  touched_constrained <- any(fit$lincon$constrained_cols[touched]) ||
    !all(which(touched) %in% fit$lincon$free_idx)
  if (fixed_nu || touched_constrained) {
    if (any(abs(centre) > 3 * spread)) {
      cli_inform(
        "Constraints on thresholds, intercepts or effects of covariates prevent standardising the covariates: consider centring them."
      )
    }
    return(raw)
  }

  std_models <- lapply(models, function(M) {
    M$gamma <- sweep(M$gamma, 2, spread, "*")
    M$kappa <- sweep(M$kappa, 2, spread, "*")
    M
  })
  std_model <- replace(model, "models", list(std_models))
  # centre and scale covariate columns
  standardise_x <- function(X) sweep(sweep(X, 2, centre, "-"), 2, spread, "/")
  std_data <- data
  std_data$X <- standardise_x(data$X)
  std_data$strata <- lapply(data$strata, standardise_x)

  # map a parameter vector between raw and standardised covariates
  convert <- function(vector, to_standard) {
    pars <- vector_to_matrices(
      if (to_standard) model else std_model,
      vector,
      data$nthr
    )
    pars <- lapply(pars, function(par) {
      if (is.null(par$gamma)) {
        return(par)
      }
      op <- if (to_standard) "*" else "/"
      gamma <- sweep(par$gamma, 2, spread, op)
      kappa <- sweep(par$kappa, 2, spread, op)
      raw <- if (to_standard) par else list(gamma = gamma, kappa = kappa)
      loadings <- par$lambda %*% inv_ib(par)
      offset <- as.vector((loadings %*% raw$gamma + raw$kappa) %*% centre) *
        (if (to_standard) 1 else -1)
      par$tau <- par$tau - rep(offset, data$cat - 1)
      par$nu[data$numeric] <- par$nu[data$numeric] + offset[data$numeric]
      par$gamma <- gamma
      par$kappa <- kappa
      par
    })
    matrices_to_vector(if (to_standard) std_model else model, pars)
  }

  list(
    model = std_model,
    cpp_inputs = cpp_inputs(std_data),
    to = function(vector) convert(vector, TRUE),
    from = function(vector) convert(vector, FALSE)
  )
}
