#' @exportS3Method print lavaanpl_internal
print.lavaanpl_internal <- function(x, ...) {
  x$sto_fit <- x$cache$sto_fit %||% x$sto_fit
  cat(
    "- Dimensions:\n",
    "  - Sample size:",
    x$data$n,
    "\n",
    "  - Items:",
    x$data$p,
    "(",
    x$data$pairs,
    " pairs)\n",
    "  - Groups:",
    x$data$ngroups,
    "\n",
    "  - Latent traits:",
    x$dims$q,
    "\n\n",
    "- Free parameters:\n",
    "  - Thresholds:",
    x$dims$tau,
    "\n",
    "  - Loadings:",
    x$dims$lambda,
    "\n",
    "  - Latent correlations:",
    x$dims$corr,
    "\n",
    "  - Latent variances:",
    x$dims$logsd,
    "\n",
    "  - Regressions:",
    x$dims$beta,
    "\n",
    "  - Residual covariances:",
    x$dims$rescov,
    "\n",
    "  - Intercepts:",
    x$dims$nu,
    "\n",
    "  - Latent means:",
    x$dims$alpha,
    "\n",
    "  - Scales:",
    x$dims$scale,
    "\n",
    "  - Effects of covariates:",
    x$dims$gamma + x$dims$kappa,
    "\n",
    "  - Total:",
    x$dims$npar,
    "\n\n"
  )
  if (isFALSE(x$fitted)) {
    cat("- Model not fitted (do.fit = FALSE).\n")
  } else if (x$method != "SA") {
    if (x$method == "SA-QN") {
      cat(
        "- Burn-in epochs: ",
        x$sto_fit$burn_epochs,
        " | preconditioner: ",
        x$sto_fit$gain,
        "\n",
        sep = ""
      )
    }
    cat(
      "- Estimate from the",
      x$method,
      "method (ucminf).\n\n",
      "   Estimation time:",
      round(x$rtime, 2),
      "s\n",
      "   Data reduction:",
      round(x$data$freq_time, 2),
      "s\n",
      "   Cores used:",
      x$cores,
      "\n"
    )
  } else {
    cat(
      "- Estimate from the",
      x$method,
      "method\n\n",
      "    Pairs per iteration:",
      x$sto_fit$pairs_per_iteration,
      "out of",
      x$data$pairs,
      "\n",
      "    Epochs: burn-in",
      x$sto_fit$burn_epochs,
      "| averaged",
      x$sto_fit$average_epochs,
      "(",
      x$sto_fit$epoch_length,
      "iterations each )\n",
      "    Rejected steps:",
      x$sto_fit$rejections,
      "(",
      x$sto_fit$rejections_averaging,
      "in the averaged phase )\n",
      "    Converged:",
      x$sto_fit$converged,
      "\n",
      "    Largest distance from the optimum:",
      if (isTRUE(x$sto_fit$check$pd)) {
        signif(x$sto_fit$check$distance, 2)
      } else if (isTRUE(x$sto_fit$check$done)) {
        "not available"
      } else {
        "not computed"
      },
      "standard errors\n",
      "    Estimation time:",
      round(x$rtime, 2),
      "s\n",
      "    Data reduction:",
      round(x$data$freq_time, 2),
      "s\n",
      "    Cores used:",
      x$cores,
      "\n"
    )
  }
  invisible(x)
}

# Replace lavaan's leading "lavaan <ver>" banner with "lavaan.pl <ver>"
replace_lavaan_header <- function(lines, lav_version, pl_version) {
  if (is.null(pl_version)) {
    pl_version <- as.character(utils::packageVersion("lavaan.pl"))
  }
  if (length(lines) > 0L && !is.null(lav_version) && nzchar(lav_version)) {
    prefix <- paste("lavaan", lav_version)
    hit <- startsWith(lines, prefix)
    if (any(hit)) {
      idx <- which(hit)[1L]
      lines[idx] <- paste0(
        "lavaan.pl ",
        pl_version,
        substr(lines[idx], nchar(prefix) + 1L, nchar(lines[idx]))
      )
    }
  }
  lines
}

#' @name show
#' @rdname lavaan.pl-class
#' @aliases show,lavaan.pl-method
#' @importFrom methods show
#' @export
setMethod("show", "lavaan.pl", function(object) {
  pl_version <- get_lavaanpl_internal(object, "version")
  lav_version <- object@version[1L]
  lav <- as(object, "lavaan")
  lav@Options$optim.method <- get_lavaanpl_internal(object, "method")
  lines <- utils::capture.output(show(lav))
  lines <- replace_lavaan_header(lines, lav_version, pl_version)
  cat(lines, sep = "\n")
})
