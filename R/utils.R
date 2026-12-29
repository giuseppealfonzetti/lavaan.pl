# Shared low-level utilities used across lavaan.pl.

# Null-coalescing operator (R 4.1 compatibility shim; base R added %||% in 4.4).
# @param x Value, used unless NULL.
# @param y Fallback.
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Abort unless `x` is TRUE or FALSE.
# @param x Value to check.
# @param name Argument name for the message.
check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    cli_abort(
      "{.arg {name}} must be {.code TRUE} or {.code FALSE}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  invisible(x)
}

# Abort with class `lavaanpl_unsupported`.
# @param msg cli message.
# @param .envir Frame for cli interpolation.
unsupported <- function(msg, .envir = parent.frame()) {
  cli_abort(msg, class = "lavaanpl_unsupported", call = NULL, .envir = .envir)
}

# Abort with class `lavaanpl_invalid_control` unless `ok`.
# @param ok Result of the check.
# @param name Control option name.
# @param rule What the option must be.
check_control <- function(ok, name, rule) {
  if (!ok) {
    cli_abort(
      "{.arg {name}} must be {rule}.",
      class = "lavaanpl_invalid_control",
      call = NULL
    )
  }
  invisible(NULL)
}

# TRUE for one finite number.
# @param x Value to check.
is_finite_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

# TRUE for one finite integer-valued scalar in [min, .Machine$integer.max].
# @param x Value to check.
# @param min Lower bound.
is_int_scalar <- function(x, min = 0L) {
  is_finite_scalar(x) &&
    x >= min &&
    x <= .Machine$integer.max &&
    x == trunc(x)
}

# Evaluate `expr` while preserving the caller's .Random.seed (seeding
# with `seed` for deterministic internal draws).
# @param expr Expression to evaluate.
# @param seed Seed for the draws.
with_rng_kept <- function(expr, seed) {
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  # restore the caller's seed, or remove the one set here
  on.exit(
    {
      if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      } else {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(as.integer(seed))
  force(expr)
}

# Evaluate `expr` with RcppParallel configured to `ncores` threads, restoring
# the previous thread setting on exit (safe across nested calls).
# @param ncores Number of threads.
# @param expr Expression to evaluate.
with_rcpp_threads <- function(ncores, expr) {
  old_threads <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS", unset = NA)
  RcppParallel::setThreadOptions(numThreads = ncores)
  on.exit(
    if (is.na(old_threads) || !nzchar(old_threads)) {
      RcppParallel::setThreadOptions(numThreads = "auto")
    } else {
      RcppParallel::setThreadOptions(numThreads = as.integer(old_threads))
    },
    add = TRUE
  )
  force(expr)
}

# One key per row, for matching identical rows.
# @param x Matrix or data frame.
row_keys <- function(x) {
  do.call(paste, unname(as.data.frame(x)))
}
