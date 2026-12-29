# Assemble trace or objective path data for `plot.lavaan.pl()`.
# @param fit Internal fit list.
# @param type `"trace"` or `"objective"`.
build_path_data <- function(fit, type) {
  sa <- fit$sto_fit$path
  qn <- fit$num_fit$path
  sa_passes <- if (!is.null(sa) && length(sa$iter) > 0L) {
    sa$iter * fit$sto_fit$pairs_per_iteration / fit$data$pairs
  } else {
    numeric(0)
  }
  qn_epochs <- if (!is.null(qn) && length(qn$epoch) > 0L) {
    qn$epoch
  } else {
    integer(0)
  }
  qn_passes <- if (length(qn_epochs) == 0L) {
    numeric(0)
  } else if (length(sa_passes) > 0L) {
    max(sa_passes) + qn_epochs
  } else {
    qn_epochs - 1
  }
  passes <- c(sa_passes, qn_passes)
  phase <- factor(
    c(
      if (length(sa_passes) > 0L) pmax(sa$phase, 1L) else integer(0),
      rep(4L, length(qn_epochs))
    ),
    1:4,
    c("Burn-in (warm-up)", "Burn-in (SQN)", "Averaging", "QN")
  )
  all_vecs <- c(sa$parameter_vector, qn$parameter_vector)
  if (length(passes) == 0L || length(all_vecs) == 0L) {
    return(data.frame())
  }
  if (type == "objective") {
    nll <- c(rep(NA, length(sa$iter)), qn$nll)
    miss <- is.na(nll)
    if (any(miss)) {
      nll[miss] <- with_rcpp_threads(
        fit$cores,
        vapply(
          all_vecs[miss],
          function(v) -eval_pl(v, fit)$pl / fit$data$n,
          numeric(1)
        )
      )
    }
    return(data.frame(passes = passes, phase = phase, objective = nll))
  }
  free_idx <- fit$lincon$free_idx
  free_names <- fit_parameter_names(fit)[free_idx]
  free_blocks <- lavaan_blocks(fit$model, fit$data$nthr)[free_idx]
  do.call(
    rbind,
    Map(
      function(ep, ph, vector) {
        tr <- transform_parameters(fit$model, vector, fit$data$nthr)
        data.frame(
          passes = ep,
          phase = ph,
          estimate = tr[free_idx],
          id = seq_along(free_idx),
          name = free_names,
          block = free_blocks
        )
      },
      passes,
      phase,
      all_vecs
    )
  )
}

# Draw the per-parameter optimisation noise stem plot.
# @param long Free-parameter table from `fit_parameters()`.
plot_noise <- function(long) {
  if (all(is.na(long$ratio))) {
    cli_warn(
      "Optimisation noise is not available (observed information not positive definite).",
      class = "lavaanpl_plot"
    )
    return(invisible(long))
  }
  long$param_idx <- stats::ave(
    seq_len(nrow(long)),
    long$block,
    FUN = seq_along
  )
  ymax <- max(long$ratio, na.rm = TRUE)
  if (!is.finite(ymax) || ymax <= 0) {
    cli_inform(
      "All optimisation noise ratios are zero (full-pair SA has no pair-sampling noise)."
    )
    ymax <- 1
  }
  tinyplot::tinyplot(
    ratio ~ param_idx,
    data = long,
    facet = ~block,
    facet.args = list(free = TRUE),
    ylim = c(0, ymax),
    type = "h",
    xlab = "Parameter index",
    ylab = "Optimisation noise / standard error",
    theme = "clean2"
  )
  invisible(long)
}

# Draw phase bands and trace or objective trajectories.
# @param long Path data frame from `build_path_data()`.
# @param method Estimation method (`"SA"`, `"SA-QN"`, or `"QN"`).
# @param type `"trace"` or `"objective"`.
plot_path <- function(long, method, type) {
  # finite padded axis limits
  pad_range <- function(vals) {
    fin <- vals[is.finite(vals)]
    if (length(fin) == 0L) return(c(0, 1))
    r <- range(fin)
    span <- diff(r)
    if (span <= 0) {
      pad <- max(abs(r[1L]) * 0.05, 0.1)
      return(c(r[1L] - pad, r[2L] + pad))
    }
    r + c(-0.04, 0.04) * span
  }
  right <- tapply(long$passes, long$phase, max)
  shown <- !is.na(right)
  right <- unname(right[shown])
  bands <- data.frame(
    phase = factor(levels(long$phase)[shown], levels(long$phase)[shown]),
    left = c(0, right[-length(right)]),
    right = right
  )
  keep_band <- bands$right > bands$left | nrow(bands) == 1L
  bands <- bands[keep_band, , drop = FALSE]
  bands$phase <- droplevels(bands$phase)
  shown_idx <- match(as.character(bands$phase), levels(long$phase))
  band_fills <- grDevices::palette.colors(4, "Tableau 10", alpha = 0.2)[
    shown_idx
  ]
  leg <- if (nrow(bands) > 1L) list(title = NULL) else FALSE
  xlab <- switch(
    method,
    SA = "Passes",
    QN = "Iterations",
    "Passes / QN iterations"
  )

  if (type == "objective") {
    plot_df <- long[is.finite(long$objective), , drop = FALSE]
    if (nrow(plot_df) < nrow(long)) {
      cli_warn(
        "Dropped {nrow(long) - nrow(plot_df)} non-finite objective point(s) from the plot.",
        class = "lavaanpl_plot"
      )
    }
    if (nrow(plot_df) == 0L) {
      cli_warn(
        "No finite objective values are available to plot.",
        class = "lavaanpl_plot"
      )
      return(invisible(long))
    }
    lim <- pad_range(plot_df$objective)
    bands$ymin <- lim[1L]
    bands$ymax <- lim[2L]
    bands$block <- NULL
    facet_args <- NULL
  } else {
    blks <- unique(long$block)
    blk_lims <- do.call(
      rbind,
      lapply(blks, function(b) {
        lim <- pad_range(long$estimate[long$block == b])
        data.frame(block = b, ymin = lim[1L], ymax = lim[2L])
      })
    )
    bands <- merge(bands, blk_lims, sort = FALSE)
    facet_args <- list(free = TRUE)
  }

  tinyplot::tinyplot(
    x = bands$left,
    y = bands$ymin,
    xmin = bands$left,
    xmax = bands$right,
    ymin = bands$ymin,
    ymax = bands$ymax,
    by = bands$phase,
    facet = bands$block,
    facet.args = facet_args,
    type = "rect",
    col = NA,
    fill = band_fills,
    yaxs = "i",
    legend = leg,
    xlab = xlab,
    ylab = if (type == "trace") {
      "Estimates"
    } else {
      "Negative pairwise log-likelihood per unit"
    },
    theme = "clean2"
  )
  if (type == "trace") {
    n_lines <- max(tapply(long$id, long$block, function(z) length(unique(z))))
    line_alpha <- min(1, max(0.25, 12 / max(1, n_lines)))
    tinyplot::tinyplot(
      estimate ~ passes | factor(id),
      data = long,
      facet = ~block,
      type = "l",
      legend = FALSE,
      col = grDevices::adjustcolor("black", alpha.f = line_alpha),
      add = TRUE
    )
  } else {
    tinyplot::tinyplot(
      objective ~ passes,
      data = plot_df,
      type = "b",
      pch = 19,
      col = "black",
      add = TRUE
    )
  }
  invisible(long)
}

#' Plots of the optimisation
#'
#' Traces of the optimisation across passes over the pairs (SA) or iterations (QN), with a background band for each phase.
#'
#' @param x A `lavaan.pl` object from [lavaan.pl()].
#' @param type `"trace"`, `"objective"`, or `"noise"` (`method = "SA"` only).
#' @param blocks lavaan model matrices to show, such as `"lambda"` or `"psi"`. If `NULL`, all of them.
#' @param ... Unused.
#' @return The plotted data, invisibly. Without the `tinyplot` package, a warning and the data.
#' @seealso [lavaanpl_diagnostics()]
#' @export
plot.lavaan.pl <- function(
  x,
  type = c("trace", "objective", "noise"),
  blocks = NULL,
  ...
) {
  fit <- get_lavaanpl_internal(x)
  require_fitted(x, "plot")
  type <- match.arg(type)
  if (!is.null(blocks) && type == "objective") {
    cli_warn(
      "{.arg blocks} is ignored when {.code type = \"objective\"}.",
      class = "lavaanpl_plot"
    )
  }
  if (type == "noise" && fit$method != "SA") {
    cli_abort(
      "Optimisation noise is only available for {.code method = \"SA\"}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  long <- if (type == "noise") {
    fit_parameters(check_sa(fit))
  } else {
    build_path_data(fit, type)
  }
  if (type != "noise" && nrow(long) == 0L) {
    cli_warn(
      "No optimisation path points were recorded.",
      class = "lavaanpl_plot"
    )
    return(invisible(long))
  }
  if (!is.null(blocks) && type != "objective") {
    long <- long[long$block %in% blocks, , drop = FALSE]
    if (nrow(long) == 0L) {
      cli_abort(
        "No parameters match the requested {.arg blocks}.",
        class = "lavaanpl_args",
        call = NULL
      )
    }
  }
  if (!requireNamespace("tinyplot", quietly = TRUE)) {
    cli_warn(
      "{.pkg tinyplot} must be installed to plot; the data are returned.",
      class = "lavaanpl_plot"
    )
    return(invisible(long))
  }
  if (type == "noise") {
    plot_noise(long)
  } else {
    plot_path(long, fit$method, type)
  }
}
