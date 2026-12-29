#' Update and Re-Fit a `lavaan.pl` Model
#'
#' Re-fit a [lavaan.pl-class] model with modified syntax or arguments, in the
#' style of [stats::update()].
#'
#' @details
#' The method edits the recorded [lavaan.pl()] call, replacing `model` (or
#' extending it via `add`) and overriding any argument supplied through `...`,
#' then re-evaluates it in the caller's environment.
#'
#' Passing `arg = NULL` drops `arg` from the recorded call, as [stats::update()]
#' does. Passing an argument under an alternate spelling recognized by
#' \pkg{lavaan} (such as `std_lv` for `std.lv`) replaces the recorded spelling
#' cleanly instead of creating duplicate options.
#'
#' Because the refit re-evaluates the recorded call, the objects it references
#' (such as `data` or `model`) must still exist in the caller's environment;
#' otherwise supply them explicitly via `update(fit, data = ...)`.
#'
#' @param object An object of class [lavaan.pl-class].
#' @param model Optional replacement model, in the same form accepted by
#'   [lavaan.pl()] (lavaan syntax or a parameter table).
#' @param add Optional lavaan syntax appended to the original model. Requires
#'   the original model to be a character syntax string, and is ignored when
#'   `model` is supplied.
#' @param ... Further arguments overriding the original [lavaan.pl()] call
#'   (e.g., `se`, `control`, `std.lv`, `data`).
#' @param evaluate Logical. If `TRUE` (default), the updated call is evaluated
#'   and the re-fitted [lavaan.pl-class] object is returned; if `FALSE`, the
#'   unevaluated call is returned for inspection.
#'
#' @returns A re-fitted [lavaan.pl-class] object, or the updated call when
#'   `evaluate = FALSE`.
#'
#' @seealso [lavaan.pl()], [lavTestLRT()]
#'
#' @examples
#' fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
#' fit2 <- update(fit, add = "y1 ~~ y2")
#' anova(fit2, fit)
#'
#' @name update
#' @rdname update
#' @aliases update,lavaan.pl-method
#' @importFrom lavaan update
#' @export
setMethod(
  "update",
  "lavaan.pl",
  function(object, model, add, ..., evaluate = TRUE) {
    cl <- object@call
    if (is.null(cl)) {
      cli_abort(
        "This fit did not record its call and cannot be updated.",
        class = "lavaanpl_update",
        call = NULL
      )
    }

    # Resolve the caller's environment because setMethod() inserts a `.local` wrapper
    # frame when the method's formals differ from the generic `update(object, ...)`.
    caller <- parent.frame(2L)
    outer_call <- match.call(
      definition = sys.function(),
      call = sys.call(-1L),
      expand.dots = FALSE
    )
    extras <- outer_call[["..."]]

    if (length(extras) > 0L) {
      extra_names <- names(extras)
      if (is.null(extra_names)) {
        extra_names <- rep("", length(extras))
      }
      for (i in seq_along(extras)) {
        nm <- extra_names[i]
        if (!nzchar(nm)) {
          next
        }
        val <- extras[[i]]
        n_args <- length(cl)
        cl <- drop_other_spellings(cl, nm)
        other_dropped <- length(cl) < n_args
        if (!is.null(val)) {
          cl[[nm]] <- val
        } else if (nm %in% names(cl)) {
          cl[[nm]] <- NULL
        } else if (!other_dropped) {
          cl[nm] <- list(NULL)
        }
      }
    }

    # verbose = TRUE and silent = TRUE cannot go together, so asking for one
    # drops the other from the recorded call unless both were supplied.
    asked <- names(extras)
    for (pair in list(c("silent", "verbose"), c("verbose", "silent"))) {
      one <- pair[[1L]]
      other <- pair[[2L]]
      drop_other <- is.element(one, asked) &&
        !is.element(other, asked) &&
        is.element(other, names(cl)) &&
        isTRUE(eval(extras[[one]], caller))
      if (drop_other) {
        cl[[other]] <- NULL
      }
    }

    model_given <- !missing(model)
    add_given <- !model_given && !missing(add)

    given <- c(names(extras), if (model_given) "model")
    not_found <- objects_not_found(cl, given, caller)
    if (length(not_found) > 0L) {
      model_lost <- add_given && "model" %in% names(not_found)
      if (isTRUE(evaluate) || model_lost) {
        abort_not_found(not_found)
      }
    }

    if (model_given) {
      cl$model <- model
    } else if (add_given) {
      orig <- cl$model
      if (is.symbol(orig) || is.call(orig)) {
        orig <- eval(orig, caller)
      }
      if (!is.character(orig)) {
        cli_abort(
          c(
            "{.arg add} cannot be used when {.arg model} is a parameter table.",
            "i" = "Supply a full replacement via {.arg model} instead."
          ),
          class = "lavaanpl_update",
          call = NULL
        )
      }
      cl$model <- paste(paste(orig, collapse = "\n"), add, sep = "\n")
    }

    if (isTRUE(evaluate)) eval(cl, caller) else cl
  }
)


# Drop arguments in `cl` that match `nm` under an alternate dot/snake spelling
# (e.g., `std.lv` when overriding with `std_lv`).
drop_other_spellings <- function(cl, nm) {
  args <- names(cl)
  if (is.null(args)) {
    return(cl)
  }
  other <- which(arg_key(args) == arg_key(nm) & args != nm)
  if (length(other) == 0L) {
    return(cl)
  }
  cl[-other]
}

update_needed_args <- c(
  "model",
  "data",
  "sample.cov",
  "sample.mean",
  "sample.nobs",
  "sample.th"
)

update_extract_fns <- c("$", "[[", "[", "@")

# Identify objects named in `cl` (not overridden in `given`) that cannot be
# found in `env`.
objects_not_found <- function(cl, given, env) {
  args <- names(cl)[-1L]
  if (is.null(args)) {
    return(list())
  }
  keys <- arg_key(args)
  given_keys <- arg_key(if (is.null(given)) character() else given)
  args <- args[keys %in% arg_key(update_needed_args) & !keys %in% given_keys]
  out <- list()
  for (arg in args) {
    name <- missing_object(cl[[arg]], env)
    if (!is.null(name)) {
      out[[arg]] <- list(name = name, expr = cl[[arg]])
    }
  }
  out
}

abort_not_found <- function(not_found) {
  args <- names(not_found)
  items <- vapply(
    seq_along(args),
    function(i) {
      name <- not_found[[i]]$name
      expr <- deparse1(not_found[[i]]$expr)
      if (is.symbol(not_found[[i]]$expr)) {
        paste0("`", args[i], "` (`", name, "`)")
      } else {
        paste0("`", name, "` in `", args[i], " = ", expr, "`")
      }
    },
    character(1)
  )
  cli_abort(
    c(
      "{.fn update} cannot find {paste(items, collapse = ', ')}.",
      "i" = "Pass it explicitly in {.fn update}."
    ),
    class = "lavaanpl_update",
    call = NULL
  )
}

# Name of the root object referenced by `expr` that is missing in `env`, or
# NULL. Direct symbols resolving to functions (such as `df` -> stats::df) count
# as missing.
missing_object <- function(expr, env) {
  direct <- TRUE
  while (is.call(expr)) {
    fn <- expr[[1L]]
    if (
      length(expr) < 2L ||
        identical(fn, as.name("::")) ||
        identical(fn, as.name(strrep(":", 3L)))
    ) {
      return(NULL)
    }
    if (!(is.symbol(fn) && as.character(fn) %in% update_extract_fns)) {
      direct <- FALSE
    }
    expr <- expr[[2L]]
  }
  if (!is.symbol(expr) || !nzchar(as.character(expr))) {
    return(NULL)
  }
  name <- as.character(expr)
  if (!exists(name, envir = env)) {
    return(name)
  }
  if (direct && is.function(get(name, envir = env))) {
    return(name)
  }
  NULL
}
