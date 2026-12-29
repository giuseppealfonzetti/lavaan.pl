#' @exportS3Method print lavaanpl_internal
print.lavaanpl_internal <- function(x, ...) {
  x$sto_fit <- current_sto_fit(x)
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
  } else {
    if (x$method != "SA") {
      if (x$method == "SA-QN") {
        st <- x$sto_fit
        cat(
          "- SA burn-in: warm-up ",
          st$warmup_iterations,
          " | SQN ",
          st$sqn_iterations,
          " | gain: ",
          st$gain,
          if (isFALSE(st$burn_in_used)) " (discarded)",
          if (length(st$logl_by_start) > 1L) {
            paste0(" | starts: ", length(st$logl_by_start))
          },
          "\n",
          sep = ""
        )
      }
      cat("- Estimate from the", x$method, "method (ucminf).\n\n")
    } else {
      st <- x$sto_fit
      dist_str <- if (isTRUE(st$check$pd)) {
        paste(signif(st$check$distance, 2), "standard errors")
      } else if (isTRUE(st$check$done)) {
        "not available"
      } else {
        "not computed"
      }
      bm <- st$batch_means
      bm_str <- if (!is.null(bm) && is.finite(bm$ratio)) {
        paste0(
          signif(bm$ratio, 2),
          if (!isTRUE(bm$fixed)) paste0(" / tol ", signif(bm$tol, 2)),
          " (",
          bm$batches,
          " batches of ",
          bm$batch_size,
          if (isTRUE(bm$capped)) ", capped",
          ")"
        )
      } else {
        "not available"
      }
      cat(
        "- Estimate from the",
        x$method,
        "method\n\n",
        "    Pairs per iteration:",
        st$pairs_per_iteration,
        "out of",
        x$data$pairs,
        "\n",
        "    Iterations: burn-in (warm-up)",
        st$warmup_iterations,
        "| burn-in (SQN)",
        st$sqn_iterations,
        "| averaging",
        st$averaged,
        paste0("(", signif(st$total_passes, 3), " passes total)\n"),
        "    Gain:",
        st$gain,
        paste0(
          "(SQN pairs: ",
          st$sqn_accepted,
          " accepted, ",
          st$sqn_skipped,
          " skipped)\n"
        ),
        "    Batch-means ratio:",
        bm_str,
        "\n",
        "    Backtracking halvings:",
        st$rejections,
        paste0(
          "(",
          st$rejections_averaging,
          " in averaging; ",
          st$skipped_averaging,
          " skipped)\n"
        ),
        "    Converged:",
        st$converged,
        "\n",
        "    Largest distance from the optimum:",
        dist_str,
        "\n"
      )
    }
    cat(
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
  lav <- as_lavaan_synced(object, show_method = TRUE)
  lines <- utils::capture.output(show(lav))
  lines <- replace_lavaan_header(lines, lav_version, pl_version)
  cat(lines, sep = "\n")
})
