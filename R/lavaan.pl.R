#' Fit CFA, SEM and Growth Models by Pairwise Likelihood
#'
#' Fit Confirmatory Factor Analysis (CFA), Structural Equation Models (SEM),
#' and Latent Growth Curve models by
#' pairwise likelihood using the `lavaan.pl` engine inside the [`lavaan`]
#' framework.
#'
#' @details Not all [`lavaan`] options can be used at present. Key options:
#' \describe{
#'   \item{\code{information}}{Only `"observed"` is currently supported.}
#'   \item{\code{se}}{`"robust.huber.white"` (default; alias `"sandwich"`), `"robust.cluster"` (default when `cluster` is specified), `"standard"`, `"first.order"`, `"bootstrap"`, or `"none"`.}
#'   \item{\code{conditional.x}}{`TRUE` whenever the model has covariates, also for numeric items.}
#' }
#'
#' @param model A description of the user-specified model using lavaan syntax or a parameter table.
#' @param data A data frame or matrix containing the observed variables.
#' @param model.type The lavaan function whose defaults are used: `"sem"`, `"cfa"`, or `"growth"`.
#' @param std.lv If `TRUE`, fix latent (residual) variances to 1.0; otherwise fix the first loading to 1.0.
#' @param ordered `TRUE` to treat all items as ordinal, `FALSE` for the lavaan default, or a character vector of
#'   ordinal item names.
#' @param estimator Must be `"PML"`.
#' @param estimator.args A list with `ncores` and `computevar_numderiv`.
#' @param start A vector of starting values in lavaan's free-parameter order, a
#'   parameter table, or a fitted `lavaan` or `lavaan.pl` object.
#' @param control Control object from [lavaanpl_control()], which also selects the method.
#' @param verbose If `TRUE`, print progress.
#' @param silent If `TRUE`, suppress warnings and messages raised during the fit
#'   (errors are still raised). Cannot be `TRUE` together with `verbose = TRUE`.
#'   Whether or not `silent` is `TRUE`, all warnings raised during the fit are
#'   recorded in `get_lavaanpl_internal(fit, "warnings")`.
#' @param ... Additional arguments passed to [`lavaan::lavaan()`], such as `test = "none"` or `samplestats = FALSE`.
#' @return An object of class [`lavaan.pl`][lavaan.pl-class].
#' @seealso [lavaan.pl-class], [lavaanpl_control()], [lavaanpl_diagnostics()]
#'
#' @references
#' Katsikatsou, M., Moustaki, I., Yang-Wallentin, F., & Jöreskog, K. G. (2012).
#' Pairwise likelihood estimation for factor analysis models with ordinal data.
#' *Computational Statistics & Data Analysis*, 56(12), 4243--4258.
#' <https://doi.org/10.1016/j.csda.2012.04.010>
#'
#' Alfonzetti, G., Bellio, R., Chen, Y., & Moustaki, I. (2025). Pairwise
#' stochastic approximation for confirmatory factor analysis of categorical
#' data. *British Journal of Mathematical and Statistical Psychology*, 78(1),
#' 22--43. <https://doi.org/10.1111/bmsp.12347>
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' summary(fit)
#' @export
lavaan.pl <- function(
  model,
  data = NULL,
  model.type = c("sem", "cfa", "growth"),
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
) {
  mc <- match.call()
  mc[[1L]] <- quote(lavaan.pl::lavaan.pl)
  model.type <- match.arg(model.type)

  check_flag(verbose, "verbose")
  check_flag(silent, "silent")
  if (verbose && silent) {
    cli_abort(
      "{.arg verbose} and {.arg silent} cannot both be {.code TRUE}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  fit_warnings <- character()
  on_fit_warning <- function(w) {
    msg <- conditionMessage(w)
    if (!msg %in% fit_warnings) {
      fit_warnings <<- c(fit_warnings, msg)
    }
    if (silent) {
      tryInvokeRestart("muffleWarning")
    }
  }
  on_fit_message <- function(m) {
    if (silent) {
      tryInvokeRestart("muffleMessage")
    }
  }

  withCallingHandlers(warning = on_fit_warning, message = on_fit_message, {
    args <- validate_lavaanpl_args(
      model = model,
      data = data,
      model.type = model.type,
      std.lv = std.lv,
      ordered = ordered,
      estimator = estimator,
      estimator.args = estimator.args,
      control = control,
      dots = list(...),
      std_lv_given = !missing(std.lv)
    )

    lavargs <- build_template_lavargs(args, model, data, ordered)
    warm <- inherits(start, "lavaan") || is.list(start)
    if (warm) {
      lavargs$start <- start
    }
    template_fn <- switch(
      model.type,
      cfa = lavaan::cfa,
      sem = lavaan::sem,
      growth = lavaan::growth
    )
    template <- do.call(template_fn, lavargs)
    template@Options$estimator.args <- list(
      ncores = args$ncores,
      computevar_numderiv = args$computevar_numderiv
    )
    pt_tpl <- lavaan::parTable(template)
    has_ustart <- is.null(start) &&
      any(pt_tpl$user == 1L & pt_tpl$free > 0L & !is.na(pt_tpl$ustart))
    spec <- spec_from_lavaan(
      template,
      if (warm || has_ustart) {
        lavaan::lav_model_get_parameters(template@Model)
      } else {
        start
      }
    )

    if (!args$do_fit) {
      return(create_unfitted_lavaanpl(
        spec = spec,
        template = template,
        control = control,
        ncores = args$ncores,
        mc = mc,
        warnings = fit_warnings
      ))
    }

    need_sandwich_se <- !args$requested_se %in% c("none", "bootstrap")
    fit <- fit_lavaanpl(
      data = spec$data,
      model = spec$model,
      control = control,
      start = spec$start,
      ncores = args$ncores,
      verbose = verbose,
      check = need_sandwich_se || !identical(lavargs$test, "none"),
      lavaan_map = spec$lavaan_map,
      dx_tol = template@Options$optim.dx.tol
    )

    vars <- NULL
    if (need_sandwich_se) {
      vars <- tryCatch(
        compute_var(fit, numderiv = args$computevar_numderiv),
        lavaanpl_not_pd = function(e) if (fit$method == "SA") NULL else stop(e)
      )
    }

    out <- create_lav_from_lavaanpl(
      fit,
      vars,
      template,
      se_type = args$requested_se
    )
    out@call <- mc

    if (identical(args$requested_se, "bootstrap")) {
      if (!is.null(args$lavargs_user$bootstrap)) {
        out@Options$bootstrap <- list(
          R = as.integer(args$lavargs_user$bootstrap)
        )
      }
      if (!is.null(args$lavargs_user$iseed)) {
        out@Options$iseed <- args$lavargs_user$iseed
      }
      boot_refit_args <- c(
        list(
          model = model,
          model.type = model.type,
          std.lv = args$std.lv,
          ordered = ordered,
          estimator = estimator,
          estimator.args = estimator.args,
          control = control
        ),
        args$lavargs_user
      )
      out <- add_bootstrap_se(
        out,
        data = data,
        refit_args = boot_refit_args,
        verbose = verbose
      )
    }

    out@external$lavaanpl_internal$warnings <- fit_warnings
    out
  })
}

#' @rdname lavaan.pl
#' @export
pmlcfa <- function(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
) {
  eval(check_wrapper_call(sys.call(), "cfa"), parent.frame())
}

#' @rdname lavaan.pl
#' @export
pmlsem <- function(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
) {
  eval(check_wrapper_call(sys.call(), "sem"), parent.frame())
}

#' @rdname lavaan.pl
#' @export
pmlgrowth <- function(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
) {
  eval(check_wrapper_call(sys.call(), "growth"), parent.frame())
}
