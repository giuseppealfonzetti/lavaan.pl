#' Summary for `lavaan.pl` Models
#'
#' Print and return a summary of a fitted `lavaan.pl` model, delegating to
#' \pkg{lavaan}'s [base::summary()] method (see [lavaan::lavaan-class]) with
#' the sandwich standard errors and pairwise likelihood test statistics
#' computed by `lavaan.pl`.
#'
#' @param object An object of class [lavaan.pl-class].
#' @param ... Additional arguments passed to \pkg{lavaan}'s `summary()` method,
#'   such as `standardized = TRUE`, `fit.measures = TRUE`, or `rsquare = TRUE`.
#'
#' @returns An object of class `c("lavaan.pl.summary", "lavaan.summary")` as
#'   returned by \pkg{lavaan}'s `summary()` method.
#'
#' @seealso [lavaan.pl-class], [parameterEstimates()], [standardizedSolution()],
#'   [fitMeasures()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' summary(fit)
#' summary(fit, standardized = TRUE)
#'
#' @name summary
#' @rdname summary
#' @aliases summary,lavaan.pl-method
#' @importFrom lavaan summary
#' @export
setMethod("summary", "lavaan.pl", function(object, ...) {
  dots <- list(...)
  lav <- as(object, "lavaan")
  lav@Options$optim.method <- get_lavaanpl_internal(object, "method")
  if (isTRUE(dots$fit.measures) && !has_sample_stats(object)) {
    dots$fit.measures <- FALSE
    res <- do.call(lavaan::summary, c(list(lav), dots))
    fm <- fitMeasures(object)
    after_idx <- match("test", names(res))
    if (is.na(after_idx)) {
      after_idx <- match("data", names(res))
    }
    if (!is.na(after_idx)) {
      res <- structure(
        append(res, list(fit = fm), after = after_idx),
        class = class(res)
      )
    } else {
      res$fit <- fm
    }
  } else {
    res <- lavaan::summary(lav, ...)
    if (isTRUE(dots$fit.measures) && !is.null(res$fit)) {
      fm <- tryCatch(
        fitMeasures(
          object,
          c("logl", "unrestricted.logl", "efp", "pl_aic", "pl_bic")
        ),
        error = function(e) NULL
      )
      if (!is.null(fm)) {
        attrs <- attributes(res$fit)
        vals <- res$fit
        for (nm in names(fm)) {
          if (is.finite(fm[[nm]])) {
            vals[[nm]] <- fm[[nm]]
          }
        }
        attrs$names <- names(vals)
        attributes(vals) <- attrs
        res$fit <- vals
      }
    }
  }
  attr(res, "lavaanpl_version") <- get_lavaanpl_internal(object, "version")
  attr(res, "lavaan_version") <- object@version[1L]
  attr(res, "lavaanpl_nd") <- if (!is.null(dots$nd)) as.integer(dots$nd) else 3L
  class(res) <- c("lavaan.pl.summary", class(res))
  res
})

replace_ic_block <- function(lines, fit, nd = 3L) {
  if (is.null(fit)) {
    return(lines)
  }
  needed <- c("logl", "efp", "pl_aic", "pl_bic")
  if (
    !all(needed %in% names(fit)) ||
      !all(is.finite(as.numeric(fit[needed])))
  ) {
    return(lines)
  }
  hdr <- which(lines == "Loglikelihood and Information Criteria:")
  if (length(hdr) == 0L) {
    return(lines)
  }
  start <- hdr[1L]
  end <- start + 1L
  while (
    end <= length(lines) &&
      (!nzchar(trimws(lines[end])) || grepl("^\\s", lines[end]))
  ) {
    end <- end + 1L
  }
  end <- end - 1L

  col_end <- 51L + nd
  h0_idx <- grep("Loglikelihood user model \\(H0\\)", lines[start:end])
  if (length(h0_idx) > 0L) {
    h0_line <- lines[start + h0_idx[1L] - 1L]
    tail_str <- substr(h0_line, 35L, nchar(h0_line))
    m <- regexpr("\\S+", tail_str)
    if (m[1L] > 0L) {
      col_end <- 34L + m[1L] + attr(m, "match.length") - 1L
    }
  }

  fmt_row <- function(label, val) {
    val_str <- formatC(as.numeric(val), format = "f", digits = nd)
    pad <- max(2L, col_end - nchar(label) - nchar(val_str))
    paste0(label, strrep(" ", pad), val_str)
  }

  has_h1 <- "unrestricted.logl" %in%
    names(fit) &&
    is.finite(fit[["unrestricted.logl"]])
  block <- c(
    "Pairwise Loglikelihood and Information Criteria:",
    "",
    fmt_row("  Loglikelihood user model (H0)", fit[["logl"]]),
    if (has_h1) {
      fmt_row(
        "  Loglikelihood unrestricted model (H1)",
        fit[["unrestricted.logl"]]
      )
    },
    "",
    fmt_row("  Effective number of parameters (efp)", fit[["efp"]]),
    fmt_row("  Pairwise Akaike (PL-AIC)", fit[["pl_aic"]]),
    fmt_row("  Pairwise Bayesian (PL-BIC)", fit[["pl_bic"]]),
    ""
  )

  before <- if (start > 1L) lines[seq_len(start - 1L)] else character(0)
  after <- if (end < length(lines)) lines[(end + 1L):length(lines)] else
    character(0)
  c(before, block, after)
}

#' @exportS3Method print lavaan.pl.summary
print.lavaan.pl.summary <- function(x, ...) {
  dots <- list(...)
  lines <- utils::capture.output(NextMethod())
  lines <- replace_lavaan_header(
    lines,
    attr(x, "lavaan_version"),
    attr(x, "lavaanpl_version")
  )
  nd <- dots$nd %||% attr(x, "lavaanpl_nd") %||% 3L
  lines <- replace_ic_block(lines, x$fit, nd = as.integer(nd))
  cat(lines, sep = "\n")
  invisible(x)
}
