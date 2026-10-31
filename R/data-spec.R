# Ordinal and numeric data specification for pairwise likelihood estimation.
# Builds a `lavaanpl_data` list with frequency tables, weights, strata, and
# group/cluster indices.
# @param data Numeric item matrix, ordinal items coded from 0.
# @param missing Missing-data treatment.
# @param weights Sampling weights.
# @param weights_type Design or frequency weights.
# @param cluster Cluster labels.
# @param group Group labels.
# @param weights_normalization Rescale weights to the total or group size.
# @param x Covariate matrix.
# @param numeric Logical flags for numeric items.
lavaanpl_data <- function(
  data,
  missing = c("listwise", "pairwise", "available.cases"),
  weights = NULL,
  weights_type = c("design", "frequency"),
  cluster = NULL,
  group = NULL,
  weights_normalization = c("total", "group"),
  x = NULL,
  numeric = NULL
) {
  # validate inputs
  missing <- match.arg(missing)
  weights_type <- match.arg(weights_type)
  weights_normalization <- match.arg(weights_normalization)
  stopifnot(
    is.matrix(data),
    is.numeric(data),
    all(is.finite(data) | is.na(data))
  )
  numeric_items <- numeric %||% rep(FALSE, ncol(data))
  stopifnot(
    is.logical(numeric_items),
    length(numeric_items) == ncol(data),
    !anyNA(numeric_items)
  )
  if (missing == "available.cases" && any(numeric_items)) {
    cli_abort(
      "{.code missing = \"available.cases\"} is not available with numeric items.",
      class = "lavaanpl_invalid_data",
      call = NULL
    )
  }
  Y <- data
  storage.mode(Y) <- "double"
  Y[, !numeric_items] <- round(Y[, !numeric_items])
  stopifnot(
    is.null(weights) ||
      (is.numeric(weights) &&
        length(weights) == nrow(Y) &&
        all(is.finite(weights)) &&
        all(weights >= 0)),
    is.null(cluster) || (length(cluster) == nrow(Y) && !anyNA(cluster)),
    is.null(group) || (length(group) == nrow(Y) && !anyNA(group)),
    is.null(x) ||
      (is.matrix(x) &&
        is.numeric(x) &&
        nrow(x) == nrow(Y) &&
        !any(is.infinite(x)))
  )
  # drop rows with missing covariates, or incomplete under listwise
  group <- group %||% rep(0, nrow(Y))
  X <- x %||% matrix(0, nrow(Y), 0)
  storage.mode(X) <- "double"
  keep_x <- stats::complete.cases(X)
  keep_y <- missing != "listwise" | stats::complete.cases(Y)
  if (!all(keep_x)) {
    cli_inform("{sum(!keep_x)} observations with missing covariates removed.")
  }
  if (!all(keep_y)) {
    cli_inform(
      "{sum(!keep_y)} incomplete observations removed ({.code missing = \"listwise\"})."
    )
  }
  keep <- keep_x & keep_y
  if (!all(keep)) {
    Y <- Y[keep, , drop = FALSE]
    X <- X[keep, , drop = FALSE]
    if (!is.null(weights)) weights <- weights[keep]
    if (!is.null(cluster)) cluster <- cluster[keep]
    group <- group[keep]
  }
  stopifnot(nrow(Y) > 0, colSums(!is.na(Y)) > 0)
  if (any(Y[, !numeric_items] < 0, na.rm = TRUE)) {
    cli_abort(
      "Ordinal items must be coded as non-negative integers starting from zero.",
      class = "lavaanpl_invalid_data",
      call = NULL
    )
  }
  # group indices and categories per item
  group_idx <- match(group, unique(group)) - 1
  G <- max(group_idx) + 1
  cat <- apply(Y, 2, max, na.rm = TRUE) + 1
  cat[numeric_items] <- 1
  stopifnot(cat[!numeric_items] > 1)
  # normalised weights and cluster indices within groups
  norm_weights <- cluster_idx <- numeric(0)
  if (!is.null(weights)) {
    norm_weights <- switch(
      weights_normalization,
      group = weights /
        stats::ave(weights, group_idx, FUN = sum) *
        stats::ave(weights, group_idx, FUN = length),
      total = weights / sum(weights) * nrow(Y)
    )
  }
  jweights <- if (weights_type == "design") norm_weights else sqrt(norm_weights)
  if (!is.null(cluster)) {
    key <- paste(group_idx, cluster)
    cluster_idx <- match(key, unique(key)) - 1
    if (
      any(tapply(cluster_idx, group_idx, function(z) length(unique(z))) < 2)
    ) {
      cli_abort(
        "Every group needs at least two clusters.",
        class = "lavaanpl_invalid_data",
        call = NULL
      )
    }
  }
  # univariate weights for available cases
  freq_start_time <- Sys.time()
  uweights <- if (missing == "available.cases") {
    rowSums(is.na(Y))
  } else {
    rep(0, nrow(Y))
  }
  uw <- if (length(norm_weights)) uweights * norm_weights else uweights
  # Distinct covariate rows and their frequency tables.
  strata <- vector("list", G)
  freq <- ufreq <- rep(list(numeric(0)), G)
  tables <- logical(G)
  stratum <- numeric(nrow(Y))
  for (g in seq_len(G)) {
    rows <- group_idx == g - 1
    yg <- Y[rows, , drop = FALSE]
    key <- row_keys(X[rows, , drop = FALSE])
    first <- if (ncol(X)) !duplicated(key) else which.max(rows) == which(rows)
    strata[[g]] <- X[rows, , drop = FALSE][first, , drop = FALSE]
    stratum[rows] <- if (ncol(X)) match(key, key[first]) - 1 else 0
    tables[g] <- use_tables(nrow(strata[[g]]), yg, cat, stratum[rows])
    if (tables[g]) {
      freq[[g]] <- cpp_pairs_freq(
        yg,
        cat,
        if (length(norm_weights)) norm_weights[rows] else numeric(0),
        stratum[rows]
      )
    }
    # univariate frequencies by stratum, item and category
    ug <- uw[rows]
    if (any(ug > 0)) {
      seen <- which(!is.na(yg) & ug > 0, arr.ind = TRUE)
      cells <- stratum[rows][seen[, 1]] *
        sum(cat) +
        cumsum(c(0, cat[-length(cat)]))[seen[, 2]] +
        yg[seen] +
        1
      added <- rowsum(ug[seen[, 1]], cells)
      ufreq[[g]] <- numeric(nrow(strata[[g]]) * sum(cat))
      ufreq[[g]][as.numeric(rownames(added))] <- added[, 1]
    }
  }
  out <- list(
    Y = Y,
    n = nrow(Y),
    p = ncol(Y),
    pairs = G * ncol(Y) * (ncol(Y) - 1) / 2,
    cat = cat,
    nthr = sum(cat - 1),
    numeric = numeric_items,
    freq = freq,
    missing = missing,
    uweights = uweights,
    ufreq = ufreq,
    weights = norm_weights,
    jweights = jweights,
    cluster = cluster_idx,
    group = group_idx,
    ngroups = G,
    X = X,
    stratum = stratum,
    strata = strata,
    tables = tables,
    freq_time = as.numeric(difftime(
      Sys.time(),
      freq_start_time,
      units = "secs"
    ))
  )
  class(out) <- "lavaanpl_data"
  out
}

# Whether frequency tables are cheaper than individual observations.
# @param strata Number of covariate strata.
# @param y Item matrix of the group.
# @param cat Categories per item.
# @param stratum Stratum index of each row.
use_tables <- function(strata, y, cat, stratum) {
  ordinal <- cat > 1
  if (strata == 1 || sum(ordinal) < 2) return(TRUE)
  # pairs from a sum and a sum of squares
  pairs_of <- function(a, b) (a^2 - b) / 2
  cells <- pairs_of(sum(cat[ordinal]), sum(cat[ordinal]^2))
  if (strata * cells > 5e7) return(FALSE)
  rows <- if (any(!ordinal)) {
    y
  } else {
    unique(cbind(stratum, y))[, -1, drop = FALSE]
  }
  categories <- rows[, ordinal, drop = FALSE]
  a <- 2 - (categories == 0) - sweep(categories, 2, cat[ordinal] - 1, "==")
  a[is.na(a)] <- 0
  strata * pairs_of(sum(cat[ordinal] - 1), sum((cat[ordinal] - 1)^2)) <
    sum(pairs_of(rowSums(a), rowSums(a^2)))
}

#' @exportS3Method print lavaanpl_data
print.lavaanpl_data <- function(x, ...) {
  cat(
    "<lavaanpl_data>",
    x$n,
    "observations,",
    x$p,
    "items (",
    x$pairs,
    "pairs )\n",
    " Numeric items:",
    sum(x$numeric),
    "\n",
    " Categories per ordinal item:",
    if (all(x$numeric)) {
      "none"
    } else {
      paste(range(x$cat[!x$numeric]), collapse = " to ")
    },
    "\n",
    " Missing values:",
    sum(is.na(x$Y)),
    "(",
    x$missing,
    ")\n",
    " Sampling weights:",
    if (length(x$weights)) "yes" else "none",
    "\n",
    " Clusters:",
    if (length(x$cluster)) length(unique(x$cluster)) else "none",
    "\n",
    " Groups:",
    x$ngroups,
    "\n",
    " Covariates:",
    ncol(x$X),
    "(",
    sum(vapply(x$strata, nrow, numeric(1))),
    "strata )\n"
  )
  invisible(x)
}

# Prepare the pattern-collapsed data list by group for the C++ routines.
# @param data `lavaanpl_data` object.
cpp_inputs <- function(data) {
  obs_weights <- if (length(data$weights)) data$weights else rep(1, data$n)
  score_weights <- if (length(data$jweights)) data$jweights else rep(1, data$n)

  # group data
  group_input <- function(g) {
    rows <- which(data$group == g)
    key <- if (any(data$numeric)) {
      seq_along(rows)
    } else {
      row_keys(cbind(data$stratum[rows], data$Y[rows, , drop = FALSE]))
    }
    first <- !duplicated(key)
    pattern_id <- match(key, key[first])
    obs_cluster <- integer(0)
    n_clusters <- 0L
    if (length(data$cluster)) {
      clusters <- factor(data$cluster[rows])
      n_clusters <- nlevels(clusters)
      obs_cluster <- as.integer(clusters) - 1L
    }
    list(
      N = length(rows),
      CAT = data$cat,
      TABLES = data$tables[g + 1],
      FREQ = data$freq[[g + 1]],
      UFREQ = data$ufreq[[g + 1]],
      STRATA = t(data$strata[[g + 1]]),
      STRATUM = data$stratum[rows[first]],
      WEIGHTS = as.numeric(rowsum(obs_weights[rows], pattern_id)),
      Y = data$Y[rows[first], , drop = FALSE],
      UWEIGHTS = data$uweights[rows[first]],
      JWEIGHTS = sqrt(as.numeric(rowsum(score_weights[rows]^2, pattern_id))),
      OBS_PATTERN = as.integer(pattern_id) - 1L,
      OBS_CLUSTER = obs_cluster,
      OBS_WEIGHT = as.numeric(obs_weights[rows]),
      NCLUSTERS = as.integer(n_clusters)
    )
  }

  lapply(seq_len(data$ngroups) - 1, group_input)
}
