#' Plots of the optimisation
#'
#' Traces of the optimisation across epochs (SA) or iterations (QN), with a background band for each phase.
#'
#' @param x A `lavaan.pl` object from [lavaan.pl()].
#' @param type `"trace"`, `"objective"`, or `"noise"` (stochastic approximation only).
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
  sa <- fit$sto_fit$path
  qn <- fit$num_fit$path
  sa_epoch <- sa$iter / fit$sto_fit$epoch_length
  epoch <- c(sa_epoch, max(0, sa_epoch) + qn$epoch - 1)
  phase <- factor(
    c(pmax(sa$phase, 1), rep(4, length(qn$epoch))),
    1:4,
    c("Burn-in", "Fisher", "Averaged", "QN")
  )
  block <- lavaan_blocks(fit$model, fit$data$nthr)
  long <- switch(
    type,
    trace = do.call(
      rbind,
      Map(
        function(ep, ph, vector) {
          data.frame(
            epoch = ep,
            phase = ph,
            estimate = transform_parameters(fit$model, vector, fit$data$nthr),
            id = seq_along(vector),
            block = block
          )
        },
        epoch,
        phase,
        c(sa$parameter_vector, qn$parameter_vector)
      )
    ),
    objective = {
      nll <- c(sa$nll, qn$nll)
      miss <- is.na(nll)
      if (any(miss)) {
        nll[miss] <- with_rcpp_threads(
          fit$cores,
          vapply(
            c(sa$parameter_vector, qn$parameter_vector)[miss],
            function(v) -eval_pl(v, fit)$pl / fit$data$n,
            numeric(1)
          )
        )
      }
      data.frame(epoch = epoch, phase = phase, objective = nll)
    },
    noise = if (fit$method == "SA") {
      fit_parameters(check_sa(fit))
    } else {
      cli_abort(
        "{.arg x} was not fitted by stochastic approximation.",
        class = "lavaanpl_args",
        call = NULL
      )
    }
  )
  if (!is.null(blocks) && type != "objective") {
    long <- long[long$block %in% blocks, ]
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
    if (all(is.na(long$ratio))) {
      cli_warn(
        "Optimisation noise is not available (observed information not positive definite).",
        class = "lavaanpl_plot"
      )
      return(invisible(long))
    }
    tinyplot::tinyplot(
      ratio ~ seq_along(ratio),
      data = long,
      facet = ~block,
      facet.args = list(free = TRUE),
      ylim = c(0, max(long$ratio, na.rm = TRUE)),
      type = "h",
      xlab = "Parameter index",
      ylab = "Optimisation noise / standard error",
      theme = "clean2"
    )
    return(invisible(long))
  }
  right <- tapply(epoch, phase, max)
  shown <- !is.na(right)
  right <- unname(right[shown])
  bands <- data.frame(
    phase = factor(levels(phase)[shown], levels(phase)[shown]),
    left = c(0, right[-length(right)]),
    right = right
  )
  if (type == "trace")
    bands <- merge(bands, data.frame(block = unique(long$block)))
  leg <- if (sum(shown) > 1L) list(title = NULL) else FALSE
  y <- if (type == "trace") long$estimate else long$objective
  lim <- range(y) + c(-0.04, 0.04) * diff(range(y))
  tinyplot::tinyplot(
    x = bands$left,
    y = rep(lim[1], nrow(bands)),
    xmin = bands$left,
    xmax = bands$right,
    ymin = lim[1],
    ymax = lim[2],
    by = bands$phase,
    facet = bands$block,
    type = "rect",
    col = NA,
    fill = grDevices::palette.colors(4, "Tableau 10", alpha = 0.2)[shown],
    yaxs = "i",
    legend = leg,
    xlab = switch(
      fit$method,
      SA = "Epochs",
      QN = "Iterations",
      "Epochs / QN iterations"
    ),
    ylab = if (type == "trace") "Estimates" else
      "Negative pairwise log-likelihood per unit",
    theme = "clean2"
  )
  if (type == "trace") {
    tinyplot::tinyplot(
      estimate ~ epoch | factor(id),
      data = long,
      facet = ~block,
      type = "l",
      legend = FALSE,
      col = "black",
      add = TRUE
    )
  } else {
    tinyplot::tinyplot(
      objective ~ epoch,
      data = long,
      type = "b",
      pch = 19,
      col = "black",
      add = TRUE
    )
  }
  invisible(long)
}
