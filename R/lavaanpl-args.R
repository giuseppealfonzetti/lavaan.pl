# Argument normalization, validation, and lavaan template option resolution for
# lavaan.pl() and its pmlcfa()/pmlsem()/pmlgrowth() wrappers.

# Canonical argument key as lavaan reads it (dot or snake case, lower case).
# @param x Argument names.
arg_key <- function(x) {
  tolower(gsub("_", ".", x, fixed = TRUE))
}

# Guard pmlcfa()/pmlsem()/pmlgrowth() against an explicit model.type argument.
# Returns the wrapper call rewritten as a lavaan.pl() call.
# @param sc The wrapper's sys.call().
# @param type Model type ("cfa", "sem", or "growth").
check_wrapper_call <- function(sc, type) {
  given <- as.character(names(sc))
  if (any(nchar(given) > 5L & startsWith("model.type", given))) {
    cli_abort(
      c(
        "{.fn {paste0('pml', type)}} sets {.arg model.type} itself.",
        "i" = "Use {.fn lavaan.pl} to choose {.arg model.type}."
      ),
      class = "lavaanpl_args",
      call = NULL
    )
  }
  sc[["model.type"]] <- type
  sc[[1L]] <- quote(lavaan.pl::lavaan.pl)
  sc
}

# Validate user arguments to lavaan.pl() and resolve effective options.
# @param model Model syntax or parameter table.
# @param data Raw data frame or matrix.
# @param model.type "cfa", "sem" or "growth".
# @param std.lv The std.lv argument.
# @param ordered The ordered argument.
# @param estimator Must be "PML".
# @param estimator.args List with ncores and computevar_numderiv.
# @param control A lavaanpl_control() object.
# @param dots lavaan options passed in `...`.
# @param std_lv_given Whether std.lv was passed explicitly.
validate_lavaanpl_args <- function(
  model,
  data,
  model.type,
  std.lv,
  ordered,
  estimator,
  estimator.args,
  control,
  dots,
  std_lv_given = FALSE
) {
  # Normalize snake_case lavaan options in `...` to canonical dot.case names
  # and reject duplicate spellings (e.g. passing both `std.lv` and `std_lv`).
  lavargs <- dots
  nms <- names(lavargs)
  if (!is.null(nms)) {
    keys <- arg_key(nms)
    dup <- unique(keys[nzchar(nms) & duplicated(keys)])
    if (length(dup) > 0L) {
      bad <- nms[keys %in% dup]
      cli_abort(
        "Duplicate argument spelling in {.code ...}: {.arg {bad}}.",
        class = "lavaanpl_args",
        call = NULL
      )
    }
    if (std_lv_given && "std.lv" %in% keys) {
      cli_abort(
        "Specify {.arg std.lv} only once (not both {.arg std.lv} and {.arg std_lv}).",
        class = "lavaanpl_args",
        call = NULL
      )
    }
    lav_opts <- names(lavaan::lavOptions())
    idx <- match(keys, arg_key(lav_opts))
    matched <- !is.na(idx)
    nms[matched] <- lav_opts[idx[matched]]
    names(lavargs) <- nms
  }

  # estimator, std.lv, estimator.args and control
  if (!identical(estimator, "PML")) {
    unsupported(
      c(
        "{.arg estimator} must be {.val PML}.",
        "i" = "Use {.code lavaan::{model.type}()} for other estimators."
      )
    )
  }
  if (!is.null(lavargs$std.lv)) {
    std.lv <- lavargs$std.lv
    lavargs$std.lv <- NULL
  }
  if (
    length(estimator.args) &&
      (is.null(names(estimator.args)) || any(!nzchar(names(estimator.args))))
  ) {
    cli_abort(
      "All elements of {.arg estimator.args} must be named.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  unknown <- setdiff(
    names(estimator.args),
    c("ncores", "computevar_numderiv")
  )
  if (length(unknown)) {
    unknown_str <- paste(unknown, collapse = ", ")
    cli_abort(
      c(
        "Unsupported {.arg estimator.args}: {unknown_str}.",
        "i" = "Use {.code control = lavaanpl_control()} for the method and {.arg start} for starting values."
      ),
      class = "lavaanpl_args",
      call = NULL
    )
  }
  if (!is.null(lavargs$optim.method)) {
    cli_abort(
      c(
        "{.arg optim.method} is not supported.",
        "i" = "Choose the method with {.code control = lavaanpl_control()}."
      ),
      class = "lavaanpl_invalid_control",
      call = NULL
    )
  }
  if (!inherits(control, c("lavaanpl_qn_control", "lavaanpl_sa_control"))) {
    cli_abort(
      "{.arg control} must be created with {.fn lavaanpl_control}.",
      class = "lavaanpl_invalid_control",
      call = NULL
    )
  }
  ncores <- estimator.args$ncores %||% 1
  computevar_numderiv <- isTRUE(estimator.args$computevar_numderiv)

  # data and missing
  if (is.null(data)) {
    msg <- "Raw {.arg data} is required for pairwise likelihood estimation."
    if ("sample.cov" %in% names(lavargs)) {
      msg <- c(
        msg,
        "i" = "Summary-matrix input ({.arg sample.cov}) is not supported for {.code estimator = \"PML\"}."
      )
    }
    unsupported(msg)
  }
  if (!is.data.frame(data) && !is.matrix(data)) {
    cli_abort(
      "{.arg data} must be a data frame or matrix.",
      class = "lavaanpl_invalid_data",
      call = NULL
    )
  }
  if ("missing" %in% names(lavargs)) {
    req_missing <- lavargs$missing
    supported_missing <- c(
      "default",
      "listwise",
      "pairwise",
      "available.cases"
    )
    if (
      !is.character(req_missing) ||
        length(req_missing) != 1L ||
        !tolower(req_missing) %in% supported_missing
    ) {
      unsupported(
        c(
          "{.code missing = {.val {req_missing}}} is not currently supported.",
          "i" = "Use {.val listwise}, {.val pairwise}, or {.val available.cases}."
        )
      )
    }
  }

  # standard errors
  has_cluster <- !is.null(lavargs$cluster)
  requested_se <- if ("se" %in% names(lavargs)) lavargs$se else "default"
  if (identical(requested_se, "default")) {
    requested_se <- if (has_cluster) "robust.cluster" else "robust.huber.white"
  }
  if (identical(requested_se, "sandwich")) {
    requested_se <- "robust.huber.white"
  }
  if (identical(requested_se, "robust.cluster") && !has_cluster) {
    cli_abort(
      "{.code se = \"robust.cluster\"} requires {.arg cluster}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }
  supported_se <- c(
    if (has_cluster) "robust.cluster",
    "robust.huber.white",
    "standard",
    "first.order",
    "bootstrap",
    "none"
  )
  if (
    !is.character(requested_se) ||
      length(requested_se) != 1L ||
      !requested_se %in% supported_se
  ) {
    unsupported(
      c(
        "{.code se = {.val {requested_se}}} is not currently supported.",
        "i" = "Supported values: {.val {supported_se}} (and {.val sandwich})."
      )
    )
  }
  if (
    identical(requested_se, "bootstrap") &&
      !is.null(lavargs$bootstrap) &&
      !is_int_scalar(lavargs$bootstrap, min = 2L)
  ) {
    cli_abort(
      "{.arg bootstrap} must be an integer >= 2 when {.code se = \"bootstrap\"}.",
      class = "lavaanpl_args",
      call = NULL
    )
  }

  # model features and do.fit
  pt <- if (is.character(model)) {
    lavaan::lavParseModelString(model, as.data.frame. = TRUE)
  } else {
    model
  }
  levels <- if (is.null(pt$level)) {
    pt$rhs[pt$op == ":" & pt$lhs == "level"]
  } else {
    pt$level[pt$level > 0L]
  }
  if (length(unique(levels)) > 1L) {
    unsupported("Multilevel models are not currently supported.")
  }
  if (!is.null(pt$efa) && any(nzchar(pt$efa))) {
    unsupported(
      "Exploratory factor analysis ({.code efa()} blocks) is not currently supported."
    )
  }
  do_fit <- if ("do.fit" %in% names(lavargs)) lavargs$do.fit else TRUE
  check_flag(do_fit, "do.fit")

  # numeric items that ordered = TRUE would treat as ordinal
  if (isTRUE(ordered)) {
    data_df <- as.data.frame(data)
    items <- intersect(lavaan::lavNames(pt, "ov.nox"), colnames(data_df))
    values <- Filter(is.numeric, data_df[items])
    continuous <- names(values)[vapply(
      values,
      function(x) {
        any(x != round(x), na.rm = TRUE) || length(unique(x[!is.na(x)])) > 10
      },
      logical(1)
    )]
    if (length(continuous)) {
      cont_str <- paste(continuous, collapse = ", ")
      cli_abort(
        c(
          "With {.code ordered = TRUE}, {cont_str} would be ordinal.",
          "x" = "Detected non-integer values or more than 10 categories.",
          "i" = "Use {.code ordered = FALSE} for numeric items, or list the ordinal items in {.arg ordered}."
        ),
        class = "lavaanpl_invalid_data",
        call = NULL
      )
    }
  }

  # information options
  allowed <- list(
    information = "observed",
    information.meat = c("first.order", "default"),
    h1.information = "structured"
  )
  for (opt in intersect(names(allowed), names(lavargs))) {
    x <- lavargs[[opt]]
    if (!is.character(x) || length(x) == 0L || !all(x %in% allowed[[opt]])) {
      unsupported(
        "Only {.val {allowed[[opt]][1]}} {.arg {opt}} is currently supported."
      )
    }
  }

  list(
    pt = pt,
    std.lv = std.lv,
    ncores = ncores,
    computevar_numderiv = computevar_numderiv,
    has_cluster = has_cluster,
    requested_se = requested_se,
    do_fit = do_fit,
    lavargs_user = lavargs
  )
}

# Build the argument list passed to lavaan::cfa()/sem()/growth(do.fit = FALSE).
# @param args Output of validate_lavaanpl_args().
# @param model,data,ordered As passed to lavaan.pl().
build_template_lavargs <- function(args, model, data, ordered) {
  lavargs <- args$lavargs_user
  lavargs$model <- model
  lavargs$data <- data
  lavargs$std.lv <- args$std.lv
  lavargs$ordered <- if (isFALSE(ordered)) NULL else ordered
  lavargs$estimator <- "PML"
  lavargs$do.fit <- FALSE
  lavargs$information <- "observed"
  lavargs$se <- if (args$requested_se %in% c("none", "bootstrap")) {
    args$requested_se
  } else {
    "robust.huber.white"
  }
  # default to mean.var.adjusted, or standard with clusters
  if (!("test" %in% names(lavargs)) || identical(lavargs$test, "default")) {
    lavargs$test <- if (args$has_cluster) "standard" else "mean.var.adjusted"
  } else if (args$has_cluster && is.character(lavargs$test)) {
    # lavaan rejects explicit "mean.var.adjusted" in clustered calls,
    # though "standard" resolves to c("standard", "mean.var.adjusted") for PML.
    extra_tests <- setdiff(lavargs$test, c("standard", "mean.var.adjusted"))
    if (length(extra_tests) == 0L && "mean.var.adjusted" %in% lavargs$test) {
      lavargs$test <- "standard"
    }
  }
  lavargs$ceq.simple <- lavargs$ceq.simple %||% FALSE
  if (
    is.null(lavargs$conditional.x) && length(lavaan::lavNames(args$pt, "ov.x"))
  ) {
    lavargs$conditional.x <- TRUE
  }
  # empty cache and no marker swap when samplestats = FALSE
  if (isFALSE(lavargs$samplestats)) {
    lavargs$slot_cache <- list()
    lavargs$bad.marker.crit <- lavargs$bad.marker.crit %||% 0
  }
  lavargs
}
