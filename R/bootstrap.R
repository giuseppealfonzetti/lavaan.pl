#' Nonparametric bootstrap for `lavaan.pl` models
#'
#' Runs nonparametric bootstrap replications using the `lavaan.pl` engine when
#' `object` is a `lavaan.pl` fit, or delegates to [lavaan::bootstrapLavaan()]
#' otherwise. Parallel execution is supported via `mizu` (shared-memory worker
#' pool).
#'
#' @param object A fitted model of class `lavaan.pl` or `lavaan`.
#' @param ... Arguments for bootstrapping. For `lavaan.pl` fits, accepts both
#'   \pkg{lavaan} 0.7 snake_case (`r`, `fun`, `keep_idx`) and dotted (`R`,
#'   `FUN`, `keep.idx`) spellings alongside `type` (`"ordinary"`), `parallel`
#'   (`"no"` or `"mizu"`), `ncpus`, `pool`, `iseed`, `verbose`, and extra
#'   arguments forwarded to `FUN`. Non-`lavaan.pl` objects are forwarded
#'   untouched to [lavaan::bootstrapLavaan()].
#' @return A matrix with one row per successful bootstrap replication, with attribute
#'   `"error.idx"` listing any failed draws (and `"boot.idx"` if `keep_idx = TRUE`).
#' @seealso [lavaan::bootstrapLavaan()], [lavaan.pl()]
#' @export
bootstrapLavaan <- function(object, ...) {
  if (!inherits(object, "lavaan.pl")) {
    return(lavaan::bootstrapLavaan(object, ...))
  }
  require_fitted(object, "bootstrapLavaan")
  caller_env <- parent.frame()
  dots <- list(...)
  nms <- names(dots) %||% rep("", length(dots))
  for (pair in list(c("R", "r"), c("FUN", "fun"), c("keep.idx", "keep_idx"))) {
    if (all(pair %in% nms)) {
      cli_abort(
        "Specify only one of {.arg {pair[1]}} or {.arg {pair[2]}}.",
        class = "lavaanpl_args",
        call = NULL
      )
    }
  }
  R <- dots$r %||% dots$R %||% 1000L
  type <- dots$type %||% "ordinary"
  FUN <- dots$fun %||% dots$FUN %||% "coef"
  pool <- dots$pool
  parallel <- if ("parallel" %in% nms) {
    match.arg(dots$parallel, c("no", "mizu"))
  } else if (!is.null(pool)) {
    "mizu"
  } else {
    "no"
  }
  consumed <- c(
    "R",
    "r",
    "type",
    "FUN",
    "fun",
    "parallel",
    "ncpus",
    "pool",
    "keep.idx",
    "keep_idx",
    "iseed",
    "verbose"
  )

  if (!identical(type, "ordinary")) {
    cli_abort(
      "Only {.code type = \"ordinary\"} is currently supported for {.cls lavaan.pl} objects.",
      class = "lavaanpl_bootstrap",
      call = NULL
    )
  }
  R <- as.integer(R)
  if (length(R) != 1L || is.na(R) || R < 1L) {
    cli_abort(
      "{.arg R} must be a positive integer.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  raw_args <- as.list(object@call)[-1L]
  refit_args <- list()
  for (nm in names(raw_args)) {
    refit_args[[nm]] <- tryCatch(
      eval(raw_args[[nm]], envir = caller_env),
      error = function(e) {
        if (identical(nm, "data")) {
          reconstruct_bootstrap_data(object)
        } else if (identical(nm, "model")) {
          lavaan::parTable(object)
        } else {
          stop(e)
        }
      }
    )
  }
  data <- if (!is.null(refit_args$data)) {
    as.data.frame(refit_args$data)
  } else {
    reconstruct_bootstrap_data(object)
  }

  bootstrap_draws(
    object,
    data,
    refit_args,
    R = R,
    iseed = dots$iseed,
    fun = if (identical(FUN, "coef")) lavaan::coef else match.fun(FUN),
    fun_args = dots[!(nms %in% consumed)],
    keep_idx = isTRUE(dots$keep_idx %||% dots$keep.idx),
    parallel = parallel,
    ncpus = dots$ncpus,
    pool = pool,
    verbose = dots$verbose %||% FALSE
  )
}

# Rebuild a data frame from the fit's @Data slot
# @param object Fitted `lavaan.pl` object.
reconstruct_bootstrap_data <- function(object) {
  d <- object@Data
  ov_names <- d@ov.names[[1L]]
  x_mat <- do.call(rbind, d@X)
  df <- as.data.frame(x_mat)
  names(df) <- ov_names
  ov_types <- d@ov$type[match(ov_names, d@ov$name)]
  for (j in which(ov_types == "ordered")) {
    df[[j]] <- ordered(df[[j]])
  }
  ovx <- lavaan::lavNames(object, "ov.x")
  if (length(ovx) > 0L) {
    exo <- as.data.frame(do.call(rbind, d@eXo))
    names(exo) <- ovx
    for (nm in ovx) {
      df[[nm]] <- exo[[nm]]
    }
  }
  if (length(d@group) > 0L && nzchar(d@group[1L])) {
    sizes <- vapply(d@X, nrow, integer(1))
    df[[d@group[1L]]] <- rep(d@group.label, sizes)
  }
  if (length(d@sampling.weights) > 0L && nzchar(d@sampling.weights[1L])) {
    df[[d@sampling.weights[1L]]] <- unlist(d@weights)
  }
  if (length(d@cluster) > 0L && nzchar(d@cluster[1L])) {
    df[[d@cluster[1L]]] <- unlist(lapply(
      d@Lp,
      function(lp) lp$cluster.idx[[2L]]
    ))
  }
  df
}

# Shared core of bootstrapLavaan() and se = "bootstrap"
# @param object Fitted `lavaan.pl` object.
# @param data Original data frame.
# @param refit_args Arguments of the original `lavaan.pl()` call.
# @param R Number of draws.
# @param iseed Seed for the draws, or NULL.
# @param fun Function applied to each refit.
# @param fun_args Extra arguments for `fun`.
# @param keep_idx Attach the resampled rows as "boot.idx".
# @param parallel "no" or "mizu".
# @param ncpus Workers for a new mizu pool.
# @param pool Existing mizu pool.
# @param verbose Report progress every 50 draws.
bootstrap_draws <- function(
  object,
  data,
  refit_args,
  R,
  iseed,
  fun,
  fun_args = list(),
  keep_idx = FALSE,
  parallel = "no",
  ncpus = NULL,
  pool = NULL,
  verbose = FALSE
) {
  refit <- refit_args
  refit$data <- NULL
  if (identical(fun, stats::coef) || identical(fun, lavaan::coef)) {
    refit$se <- "none"
    refit$test <- "none"
  } else if (
    identical(refit$se, "bootstrap") ||
      identical(object@Options$se, "bootstrap")
  ) {
    refit$se <- "none"
  }
  refit$bootstrap <- NULL
  refit$iseed <- NULL
  refit$do.fit <- NULL
  refit$parallel <- NULL
  refit$ncpus <- NULL
  refit$verbose <- FALSE
  refit$silent <- TRUE
  refit$start <- lavaan::coef(as(object, "lavaan"))
  est_args <- if (is.list(refit$estimator.args)) {
    refit$estimator.args
  } else {
    list()
  }
  est_args$ncores <- 1L
  refit$estimator.args <- est_args

  n <- nrow(data)
  group <- object@Data@group
  draw <- function() {
    if (length(group) == 0L || !nzchar(group[1L])) {
      return(replicate(R, sample.int(n, n, replace = TRUE), simplify = FALSE))
    }
    group_rows <- split(seq_len(n), data[[group[1L]]])
    replicate(
      R,
      unlist(
        lapply(
          group_rows,
          function(rows) {
            rows[sample.int(length(rows), length(rows), replace = TRUE)]
          }
        ),
        use.names = FALSE
      ),
      simplify = FALSE
    )
  }
  boot_indices <- if (!is.null(iseed)) {
    with_rng_kept(draw(), seed = iseed)
  } else {
    draw()
  }

  results <- if (identical(parallel, "mizu")) {
    if (!requireNamespace("mizu", quietly = TRUE)) {
      cli_abort(
        "Package {.pkg mizu} is required for {.code parallel = \"mizu\"}.",
        class = "lavaanpl_bootstrap",
        call = NULL
      )
    }
    if (is.null(pool)) {
      pool <- mizu::mizu_current_pool() %||% mizu::mizu_default_pool()
    }
    if (is.null(pool)) {
      pool <- mizu::mizu_pool(
        n_workers = ncpus %||%
          max(
            1L,
            min(2L, parallel::detectCores(logical = FALSE) - 1L),
            na.rm = TRUE
          )
      )
      on.exit(mizu::mizu_pool_stop(pool), add = TRUE)
    }
    raw <- mizu::mizu_collect(mizu::mizu_map(
      .pool = pool,
      .x = boot_indices,
      .f = run_bootstrap_draw,
      data_orig = data,
      refit_args = refit,
      fun = fun,
      fun_args = fun_args
    ))
    lapply(raw, function(x) if (mizu::mizu_is_remote_error(x)) NULL else x)
  } else {
    lapply(seq_len(R), function(b) {
      res <- run_bootstrap_draw(boot_indices[[b]], data, refit, fun, fun_args)
      if (verbose && b %% 50L == 0L) {
        cli_inform("Bootstrap draw {b} / {R}")
      }
      res
    })
  }

  ok <- !vapply(results, is.null, logical(1))
  if (!any(ok)) {
    cli_abort(
      "All bootstrap replications failed.",
      class = "lavaanpl_bootstrap",
      call = NULL
    )
  }
  mat <- do.call(rbind, results[ok])
  attr(mat, "error.idx") <- which(!ok)
  if (isTRUE(keep_idx)) {
    attr(mat, "boot.idx") <- do.call(rbind, boot_indices[ok])
  }
  mat
}

# Refit one resample and apply `fun`. Used by mizu workers.
# @param idx Resampled row indices.
# @param data_orig Original data frame.
# @param refit_args Cleaned `lavaan.pl()` arguments.
# @param fun Function applied to the refit.
# @param fun_args Extra arguments for `fun`.
run_bootstrap_draw <- function(idx, data_orig, refit_args, fun, fun_args) {
  boot_data <- data_orig[idx, , drop = FALSE]
  fit_b <- tryCatch(
    do.call(lavaan.pl::lavaan.pl, c(list(data = boot_data), refit_args)),
    error = function(e) NULL
  )
  if (is.null(fit_b)) {
    return(NULL)
  }
  tryCatch(do.call(fun, c(list(fit_b), fun_args)), error = function(e) NULL)
}

# Called by lavaan.pl() when se = "bootstrap"
# @param out Fitted `lavaan.pl` object.
# @param data Original data.
# @param refit_args Arguments for refitting.
# @param verbose Report progress.
add_bootstrap_se <- function(
  out,
  data,
  refit_args,
  verbose = FALSE
) {
  boot_start <- Sys.time()
  boot_opt <- out@Options$bootstrap
  R <- if (is.list(boot_opt)) boot_opt$R else boot_opt
  if (is.null(R)) {
    R <- 1000L
  }
  R <- as.integer(R)
  if (length(R) != 1L || is.na(R) || R < 2L) {
    cli_abort(
      "{.arg bootstrap} must be an integer >= 2 when {.code se = \"bootstrap\"}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  boot_coef <- bootstrap_draws(
    out,
    as.data.frame(data),
    refit_args,
    R = R,
    iseed = out@Options$iseed,
    fun = lavaan::coef,
    verbose = verbose
  )
  B <- nrow(boot_coef)
  if (B < 2L) {
    cli_abort(
      "At least two successful bootstrap replications are required for {.code se = \"bootstrap\"}.",
      class = "lavaanpl_bootstrap",
      call = NULL
    )
  }
  vcov_mat <- stats::cov(boot_coef) * (B - 1) / B

  out@boot <- list(coef = boot_coef)
  out <- populate_lavaan_se(
    out,
    vcov_mat = vcov_mat,
    se_type = "bootstrap",
    information = out@Options$information[1L]
  )
  boot_time <- as.numeric(difftime(Sys.time(), boot_start, units = "secs"))
  out@timing$vcov <- out@timing$vcov + boot_time
  out@timing$total <- out@timing$total + boot_time
  out
}
