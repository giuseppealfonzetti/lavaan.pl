# Fit factor models for ordinal and numeric data by pairwise likelihood
# and return an internal `lavaanpl_internal` fit list.
# @param data `lavaanpl_data` object.
# @param model `lavaanpl_model` or `lavaanpl_groups` model.
# @param control Control object from `lavaanpl_control()`.
# @param start Optional starting parameter vector.
# @param ncores Number of threads.
# @param verbose Print progress messages.
# @param check Run the SA convergence check now.
# @param lavaan_map Map from engine to lavaan parameters.
# @param do_fit FALSE returns the object unfitted.
# @param dx_tol Largest gradient per observation for QN convergence.
fit_lavaanpl <- function(
  data,
  model,
  control = lavaanpl_control(),
  start = NULL,
  ncores = 1,
  verbose = FALSE,
  check = TRUE,
  lavaan_map = NULL,
  do_fit = TRUE,
  dx_tol = 1e-3,
  numderiv = FALSE
) {
  start_time <- Sys.time()
  # validate inputs. a single model becomes one group.
  stopifnot(
    inherits(data, "lavaanpl_data"),
    inherits(model, c("lavaanpl_model", "lavaanpl_groups")),
    inherits(control, c("lavaanpl_qn_control", "lavaanpl_sa_control")),
    data$p == model$p
  )
  if (inherits(model, "lavaanpl_model")) {
    model <- lavaanpl_groups(list(model))
  }
  models <- model$models
  same_numeric <- all(vapply(
    models,
    function(x) identical(x$numeric, unname(data$numeric)),
    logical(1)
  ))
  if (!same_numeric) {
    cli_abort(
      "{.arg data} and {.arg model} must declare the same numeric items.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  if (data$ngroups != length(models)) {
    n_models <- length(models)
    cli_abort(
      "{.arg data} has {data$ngroups} groups, {.arg model} has {n_models}.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  for (m in models) {
    if (ncol(m$gamma) > 0 && ncol(m$gamma) != ncol(data$X)) {
      cli_abort(
        "{.arg gamma} and {.arg kappa} must have one column per covariate of {.arg data}.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
  }

  # dimensions and linear constraints.
  nthr <- data$nthr
  blocks <- parameter_blocks(model, nthr)
  lc <- lincon(model, nthr)
  dims <- c(
    list(q = model$models[[1]]$q),
    as.list(table(factor(
      blocks,
      names(parameter_layout(model$models[[1]], nthr))
    ))),
    list(npar = length(lc$free_idx))
  )

  # internal fit object. Returned here when unfitted.
  inputs <- cpp_inputs(data)
  fit <- structure(
    list(
      data = data,
      model = model,
      control = control,
      dims = dims,
      method = control_method(control),
      lincon = lc,
      blocks = blocks,
      cpp_inputs = inputs,
      lavaan_map = lavaan_map,
      version = as.character(utils::packageVersion("lavaan.pl")),
      cores = ncores,
      dx_tol = dx_tol
    ),
    class = "lavaanpl_internal"
  )
  if (!do_fit) {
    fit$fitted <- FALSE
    fit$cache <- new.env(parent = emptyenv())
    return(fit)
  }

  # start values, standardised covariates, then SA or QN.
  fit <- with_rcpp_threads(ncores, {
    fit$init <- prepare_initial_values(fit, start, verbose)

    std <- standardise_covariates(fit)

    if (fit$method == "SA") {
      fit_with_sa(fit, std, verbose, check, numderiv = numderiv)
    } else {
      fit_with_qn(fit, std, verbose)
    }
  })
  fit$cache <- new.env(parent = emptyenv())

  fit$rtime <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  if (verbose) {
    secs <- round(fit$rtime, 2)
    cli_inform("Done! ({secs} secs)")
  }
  fit
}
