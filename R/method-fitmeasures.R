# Whether the fit stores sample statistics (FALSE with samplestats = FALSE).
# @param object A fitted lavaan.pl object.
has_sample_stats <- function(object) {
  ss <- object@SampleStats
  stats <- c(ss@cov, ss@th, ss@res.cov, ss@res.th)
  any(vapply(stats, Negate(is.null), logical(1)))
}

# fitMeasures() method: lavaan's measures plus pairwise logl, efp, PL-AIC/BIC.
# @param object A fitted lavaan.pl object.
# @param fit.measures Measures to return, or "all" / "default".
# @param ... Passed to lavaan::fitMeasures().
# @param fit_measures Snake-case spelling of `fit.measures`.
compute_lavaanpl_fit_measures <- function(
  object,
  fit.measures = "all",
  ...,
  fit_measures = fit.measures
) {
  fit.measures <- tolower(fit_measures)
  # pairwise logl, effective parameters and information criteria
  ll_obj <- tryCatch(logLik(object), error = function(e) NULL)
  pl_extras <- if (!is.null(ll_obj)) {
    logl <- as.numeric(ll_obj)
    efp <- as.numeric(attr(ll_obj, "df"))
    n_obs <- as.numeric(attr(ll_obj, "nobs"))
    h1_logl <- object@h1$logl$loglik
    c(
      logl = logl,
      if (!is.null(h1_logl) && is.finite(h1_logl)) {
        c(unrestricted.logl = as.numeric(h1_logl))
      },
      efp = efp,
      pl_aic = -2 * logl + 2 * efp,
      pl_bic = -2 * logl + log(n_obs) * efp
    )
  } else {
    numeric(0)
  }

  everything <- identical(fit.measures, "all") ||
    identical(fit.measures, "default")
  lav_requested <- if (everything) {
    fit.measures
  } else {
    setdiff(fit.measures, names(pl_extras))
  }
  # without sample statistics lavaan cannot compute the residual measures
  if (!has_sample_stats(object)) {
    keys <- c(
      "npar",
      "ntotal",
      "fmin",
      "chisq",
      "df",
      "pvalue",
      "chisq.scaled",
      "df.scaled",
      "pvalue.scaled",
      "chisq.scaling.factor",
      "baseline.chisq",
      "baseline.df",
      "baseline.pvalue",
      "cfi",
      "tli",
      "baseline.chisq.scaled",
      "baseline.df.scaled",
      "baseline.pvalue.scaled",
      "baseline.chisq.scaling.factor",
      "cfi.scaled",
      "tli.scaled"
    )
    lav_requested <- if (everything) keys else intersect(lav_requested, keys)
  }

  # lavaan refuses test = "none", so the test-free measures are built here
  lav_out <- if (
    identical(object@Options$test, "none") || length(object@test) == 0L
  ) {
    c(
      npar = object@optim$npar,
      ntotal = sum(unlist(object@Data@nobs)),
      fmin = object@optim$fx,
      if (length(object@test) > 0L) {
        c(
          chisq = object@test[[1L]]$stat,
          df = object@test[[1L]]$df,
          pvalue = object@test[[1L]]$pvalue
        )
      }
    )
  } else if (length(lav_requested) > 0L) {
    lavaan::fitMeasures(as(object, "lavaan"), fit.measures = lav_requested, ...)
  }

  # all/default: lavaan's set with the pairwise measures appended
  if (everything) {
    out <- lav_out
    for (nm in names(pl_extras)) out[[nm]] <- pl_extras[[nm]]
    if (length(object@test) > 0L) {
      attr(out, "standard.test") <- names(object@test)[1L]
      if ("mean.var.adjusted" %in% names(object@test)) {
        attr(out, "scaled.test") <- "mean.var.adjusted"
      }
    }
    return(structure(out, class = c("lavaan.vector", "numeric")))
  }
  # requested subset, NA for unknown names
  all_measures <- c(lav_out, pl_extras)
  keep <- intersect(fit.measures, names(all_measures))
  out <- rep(NA, length(fit.measures))
  names(out) <- fit.measures
  out[keep] <- all_measures[keep]
  structure(out, class = c("lavaan.vector", "numeric"))
}


#' Fit Measures for `lavaan.pl` Models
#'
#' Extract goodness-of-fit measures and composite-likelihood information
#' criteria (`logl`, `efp`, `pl_aic`, `pl_bic`) from a fitted `lavaan.pl` model.
#'
#' @param object An object of class [lavaan.pl-class].
#' @param fit.measures,fit_measures Character vector of fit measures to
#'   compute, or `"all"` / `"default"`.
#' @param ... Additional arguments passed to [lavaan::fitMeasures()].
#'
#' @returns A named numeric vector of class `c("lavaan.vector", "numeric")`.
#'
#' @seealso [logLik()], [lavTestLRT()], [summary()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' fitMeasures(fit, c("chisq.scaled", "df.scaled", "pvalue.scaled", "pl_aic", "pl_bic"))
#'
#' @name fitMeasures
#' @rdname fitMeasures
#' @aliases fitMeasures,lavaan.pl-method fitmeasures,lavaan.pl-method
#' @importFrom lavaan fitMeasures fitmeasures
#' @export
setMethod("fitMeasures", "lavaan.pl", compute_lavaanpl_fit_measures)

#' @rdname fitMeasures
#' @export
setMethod("fitmeasures", "lavaan.pl", compute_lavaanpl_fit_measures)
