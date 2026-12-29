#' Likelihood ratio test for nested models
#'
#' @param object Object of class `lavaan`.
#' @param ... Further objects of class `lavaan`, and arguments for [lavaan::lavTestLRT()]
#'   (including `model_names` / `model.names`).
#' @return An object of class `anova`, as [lavaan::lavTestLRT()]. When all models are of class
#'   `lavaan.pl`, the difference tests are adjusted pairwise likelihood ratio tests.
#' @export
lavTestLRT <- function(object, ...) {
  dots <- list(...)
  names(dots) <- chartr(".", "_", names(dots))
  if (sum(names(dots) %in% "model_names") > 1) {
    cli_abort(
      "Specify only one of {.arg model.names} or {.arg model_names}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  modp <- vapply(dots, inherits, logical(1), "lavaan")
  mods <- c(list(object), dots[modp])
  model_names <- dots$model_names %||%
    call_model_names(match.call(expand.dots = FALSE), modp)
  ours <- length(mods) > 1 &&
    all(vapply(mods, inherits, logical(1), "lavaan.pl")) &&
    (is.null(dots$method) ||
      tolower(gsub("[-_.]", "", dots$method)) %in%
        c("default", "meanvaradjustedplrt")) &&
    (is.null(dots$type) || tolower(dots$type) == "chisq")
  if (!ours) {
    if (is.null(dots$model_names) && any(modp)) {
      return(lavaan::lavTestLRT(object, ..., model_names = model_names))
    }
    return(lavaan::lavTestLRT(object, ...))
  }
  if (
    !is.null(dots$test) &&
      !all(dots$test %in% c("default", "mean.var.adjusted.PLRT"))
  ) {
    unsupported(
      "Only {.val mean.var.adjusted.PLRT} is supported for {.cls lavaan.pl} {.fn lavTestLRT}."
    )
  }
  if (!is.character(model_names) || length(model_names) != length(mods)) {
    cli_abort(
      "{.arg model_names} must be a character vector of length {length(mods)}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  names(mods) <- make.unique(model_names)
  for (m in mods) {
    require_fitted(m, "lavTestLRT")
  }
  fits <- lapply(mods, get_lavaanpl_internal)
  for (i in seq_along(fits)) {
    fits[[i]] <- check_sa(fits[[i]])
    if (identical(current_sto_fit(fits[[i]])$check$pd, FALSE)) {
      cli_abort(
        "Observed information is not positive definite for model {.val {names(mods)[i]}}.",
        class = "lavaanpl_not_pd",
        call = NULL
      )
    }
  }
  ord <- order(-vapply(fits, function(x) x$dims$npar, numeric(1)))
  mods <- mods[ord]
  fits <- fits[ord]

  stat_delta <- df_delta <- rep(NA, length(mods))
  for (m in seq_len(length(mods) - 1)) {
    out <- compute_plrt(fits[[m + 1]], h1 = fits[[m]])$model
    stat_delta[m + 1] <- out$stat.scaled
    df_delta[m + 1] <- out$df.scaled
  }

  # extract one field from each model's test slot
  test_col <- function(field) {
    vapply(
      mods,
      function(x) {
        as.numeric(if (length(x@test) > 0L) x@test[[1]][[field]] else NA)
      },
      numeric(1)
    )
  }
  val <- data.frame(
    Df = test_col("df"),
    PL_AIC = vapply(mods, stats::AIC, numeric(1)),
    PL_BIC = vapply(mods, stats::BIC, numeric(1)),
    Chisq = test_col("stat"),
    `Chisq diff` = stat_delta,
    `Df diff` = df_delta,
    `Pr(>Chisq)` = stats::pchisq(stat_delta, df_delta, lower.tail = FALSE),
    row.names = names(mods),
    check.names = FALSE
  )
  attr(val, "heading") <- paste0(
    "\nMean and Variance Adjusted Chi-Squared Difference Test (method = ",
    dQuote("mean.var.adjusted.PLRT"),
    ", lavaan.pl)\n"
  )
  class(val) <- c("anova", class(val))
  val
}

call_model_names <- function(mc, modp) {
  vapply(c(list(mc$object), as.list(mc$...)[modp]), deparse1, character(1))
}
