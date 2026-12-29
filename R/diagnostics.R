# Parameter names on lavaan's labels, falling back to engine names.
# @param fit Internal fit list.
fit_parameter_names <- function(fit) {
  lav_idx <- fit$lavaan_map$idx
  ifelse(
    lav_idx > 0L,
    fit$lavaan_map$names[pmax(lav_idx, 1L)],
    parameter_names(fit$data, fit$model)
  )
}

# Free parameters of a fit with sampling SE, distance, and SA noise.
# @param fit Internal fit list.
fit_parameters <- function(fit) {
  vars <- tryCatch(compute_var(fit), lavaanpl_not_pd = function(e) NULL)
  out <- data.frame(
    name = fit_parameter_names(fit),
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
  out[fit$lincon$free_idx, , drop = FALSE]
}

# Build the per-phase effort table for `lavaanpl_diagnostics()`.
# @param fit Internal fit list.
diagnostics_phases <- function(fit) {
  st <- fit$sto_fit
  qn <- fit$num_fit
  sa <- fit$method != "QN"
  num <- fit$method != "SA"
  # one phase summary row
  phase_row <- function(phase, iterations, passes, seconds) {
    data.frame(
      phase = phase,
      iterations = iterations,
      passes = passes,
      seconds = unname(seconds)
    )
  }
  # gradient and Fisher pair evaluations in passes
  sa_passes <- function(iters, fisher_pairs = 0) {
    (iters * st$pairs_per_iteration + fisher_pairs) / fit$data$pairs
  }
  rbind(
    if (sa) {
      phase_row(
        "Burn-in (warm-up)",
        st$warmup_iterations,
        sa_passes(st$warmup_iterations, st$warmup_fisher_pairs),
        st$time[["warmup"]]
      )
    },
    if (sa && st$sqn_iterations > 0L) {
      phase_row(
        "Burn-in (SQN)",
        st$sqn_iterations,
        sa_passes(st$sqn_iterations, st$sqn_fisher_pairs),
        st$time[["sqn"]]
      )
    },
    if (sa && num && isTRUE(st$fisher_computed)) {
      phase_row("Fisher", 1L, 1, st$time[["fisher"]])
    },
    if (num) {
      phase_row("QN", qn$info[["neval"]], qn$info[["neval"]], qn$rtime)
    } else {
      phase_row(
        "Averaging",
        st$averaged,
        sa_passes(st$averaged),
        st$time[["averaging"]]
      )
    }
  )
}

# Build the convergence check table for `lavaanpl_diagnostics()`.
# @param fit Internal fit list.
# @param pars Free-parameter table from `fit_parameters()`.
# @param pd Whether observed information is positive definite.
diagnostics_checks <- function(fit, pars, pd) {
  st <- fit$sto_fit
  qn <- fit$num_fit
  sa <- fit$method != "QN"
  num <- fit$method != "SA"
  # format worst coordinate value and name
  worst <- function(x) {
    if (!pd || length(x) == 0L || all(is.na(x))) {
      return("not available")
    }
    i <- which.max(x)
    paste0(format(signif(x[i], 2)), " (", pars$name[i], ")")
  }
  # one diagnostic check row
  check <- function(name, value, ok = NA) {
    data.frame(check = name, value = as.character(value), ok = ok)
  }
  rbind(
    check("Observed information positive definite", pd, pd),
    check(
      "Largest coordinate one-Newton-step/standard error",
      worst(pars$distance),
      if (num || !pd) NA else !isTRUE(st$check$biased)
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
        if (sa && isFALSE(st$burn_in_used)) {
          check("Burn-in iterate", "discarded (started QN from initial values)")
        },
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
      bm <- st$batch_means
      bm_val <- if (!is.null(bm) && is.finite(bm$ratio)) {
        base <- paste0(
          format(signif(bm$ratio, 2)),
          if (!isTRUE(bm$fixed)) {
            paste0(
              if (bm$ratio <= bm$tol) " <= " else " > ",
              format(signif(bm$tol, 2))
            )
          },
          " (",
          bm$batches,
          " batches of ",
          bm$batch_size,
          ")"
        )
        if (isTRUE(bm$capped)) paste(base, "[capped]") else base
      } else {
        "not available (< 2 batches)"
      }
      bm_ok <- if (is.null(bm) || isTRUE(bm$fixed)) NA else isTRUE(bm$stopped)
      sqn_val <- paste0(
        st$sqn_accepted,
        " accepted, ",
        st$sqn_skipped,
        " skipped (gain: ",
        st$gain,
        ")"
      )
      rbind(
        check("Batch-means noise / naive SE", bm_val, bm_ok),
        check("Largest optimisation noise / standard error", worst(pars$ratio)),
        check("SQN curvature pairs", sqn_val),
        check(
          "Skipped steps in averaging",
          st$skipped_averaging,
          st$skipped_averaging == 0
        ),
        check("Halved steps in averaging", st$halved_averaging),
        check("Backtracking halvings", st$rejections)
      )
    }
  )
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
  pd <- nrow(pars) > 0L && !all(is.na(pars$se))
  out <- list(
    method = fit$method,
    converged = if (fit$method == "SA") {
      isTRUE(fit$sto_fit$converged)
    } else {
      isTRUE(fit$num_fit$converged)
    },
    seconds = fit$rtime,
    phases = diagnostics_phases(fit),
    checks = diagnostics_checks(fit, pars, pd),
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
