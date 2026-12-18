# Free parameters of a fit, with their precision (name, block, estimate, se,
# distance, and for SA noise and ratio).
fit_parameters <- function(fit) {
  vars <- if (!identical(fit$sto_fit$check$pd, FALSE)) {
    tryCatch(compute_var(fit), lavaanpl_not_pd = function(e) NULL)
  }
  lav_idx <- fit$lavaan_map$idx
  out <- data.frame(
    name = ifelse(
      lav_idx > 0L,
      fit$lavaan_map$names[pmax(lav_idx, 1L)],
      parameter_names(fit$data, fit$model)
    ),
    block = lavaan_blocks(fit$model, fit$data$nthr),
    estimate = transform_parameters(
      fit$model,
      fit$parameter_vector,
      fit$data$nthr
    ),
    se = NA,
    distance = NA
  )
  if (fit$method == "SA") {
    out[c("noise", "ratio")] <- NA
  }
  if (!is.null(vars)) {
    out$se <- vars$se
    out$distance <- vars$distance
    if (fit$method == "SA") {
      out$noise <- sqrt(pmax(vars$optimisation_noise, 0))
      out$ratio <- ifelse(out$se > 0, out$noise / out$se, 0)
    }
  }
  out[fit$lincon$free_idx, ]
}

#' Diagnostics of the optimisation
#'
#' @param object A `lavaan.pl` object from [lavaan.pl()].
#' @return An object of class `lavaanpl_diagnostics`.
#' @seealso [plot.lavaan.pl()], [lavaanpl_control()]
#' @examples
#' fit <- pmlcfa(
#'   "eta =~ y1 + y2 + y3 + y4 + y5",
#'   LSAT,
#'   std.lv = TRUE,
#'   control = lavaanpl_control("SA")
#' )
#' lavaanpl_diagnostics(fit)
#' @export
lavaanpl_diagnostics <- function(object) {
  fit <- get_lavaanpl_internal(object)
  require_fitted(object, "lavaanpl_diagnostics")
  fit <- check_sa(fit)
  pars <- fit_parameters(fit)
  st <- fit$sto_fit
  qn <- fit$num_fit
  sa <- fit$method != "QN"
  num <- fit$method != "SA"
  burn <- if (sa) unname(st$time[c("burn_in", if (num) "fisher")]) else NULL
  last <- if (num) max(0, fit$rtime - sum(burn)) else st$time[["averaging"]]
  phases <- data.frame(
    phase = c(
      if (sa) "Burn-in",
      if (sa && num) "Fisher",
      if (num) "QN" else "Averaged"
    ),
    epochs = c(
      if (sa) st$burn_epochs,
      if (sa && num) as.integer(isTRUE(st$fisher_computed)),
      if (num) qn$info[["neval"]] else st$average_epochs
    ),
    seconds = c(burn, last)
  )
  pd <- !all(is.na(pars$se))
  worst <- function(x) {
    if (pd)
      paste0(format(signif(max(x), 2)), " (", pars$name[which.max(x)], ")") else
      "not available"
  }
  check <- function(name, value, ok = NA) {
    data.frame(check = name, value = as.character(value), ok = ok)
  }
  checks <- rbind(
    check("Observed information positive definite", pd, pd),
    check(
      "Largest coordinate one-Newton-step/standard error",
      worst(pars$distance),
      if (num) NA else !st$check$biased
    ),
    if (num) {
      rbind(
        check("QN", qn$message),
        check(
          "QN evaluations",
          paste(qn$info[["neval"]], "out of", fit$control$maxeval),
          qn$info[["neval"]] < fit$control$maxeval || isTRUE(qn$converged)
        ),
        check(
          "Largest gradient per observation",
          format(signif(qn$info[["maxgradient"]], 2)),
          isTRUE(qn$converged)
        ),
        if (length(st$logl_by_start) > 1) {
          ends <- st$logl_by_start[is.finite(st$logl_by_start)]
          spread <- if (length(ends) > 1) diff(range(ends)) else 0
          check(
            "Pairwise log-likelihood spread across starts",
            format(signif(spread, 2)),
            spread <= 1e-3
          )
        }
      )
    } else {
      rbind(
        check("Largest optimisation noise / standard error", worst(pars$ratio)),
        check(
          "Skipped steps in the averaged phase",
          st$skipped_averaging,
          st$skipped_averaging == 0
        ),
        check("Halved steps in the averaged phase", st$halved_averaging),
        check("Rejected steps", st$rejections)
      )
    }
  )
  out <- list(
    method = fit$method,
    converged = if (num) object@optim$converged else st$converged,
    seconds = fit$rtime,
    phases = phases,
    checks = checks,
    parameters = pars
  )
  class(out) <- "lavaanpl_diagnostics"
  out
}

#' @rdname lavaanpl_diagnostics
#' @param x A `lavaanpl_diagnostics` object.
#' @param ... Ignored.
#' @export
print.lavaanpl_diagnostics <- function(x, ...) {
  cat(
    x$method,
    "fit:",
    if (isTRUE(x$converged)) "converged" else "NOT converged",
    paste0("(", signif(x$seconds, 3), " s)"),
    "\n\n"
  )
  print(x$phases, row.names = FALSE, digits = 3)
  cat(
    "\n",
    paste0(
      ifelse(x$checks$ok %in% FALSE, "! ", "  "),
      x$checks$check,
      ": ",
      x$checks$value,
      "\n"
    ),
    sep = ""
  )
  invisible(x)
}
