# Build lavaan.pl inputs (`DATA`, `MODEL`, `START`) from an unfitted lavaan
# template (`do.fit = FALSE`).
# @param template Unfitted lavaan object.
# @param start lavaan free-parameter vector, or NULL.
spec_from_lavaan <- function(template, start = NULL) {
  pt <- lavaan::parTable(template)
  ovx <- lavaan::lavNames(template, "ov.x")

  # unsupported features
  if (template@Data@nlevels > 1L) {
    unsupported("Multilevel models are not currently supported.")
  }
  if (length(ovx) && !isTRUE(template@Options$conditional.x)) {
    unsupported("{.code conditional.x = FALSE} is not currently supported.")
  }
  if (length(ovx) && !isTRUE(template@Options$fixed.x)) {
    unsupported("{.code fixed.x = FALSE} is not currently supported.")
  }
  ov <- match(template@Data@ov.names[[1]], template@Data@ov$name)
  numeric_items <- template@Data@ov$type[ov] != "ordered"
  if (any(pt$op == "<~")) {
    unsupported("Composites ({.code <~}) are not currently supported.")
  }
  if (
    nrow(template@Model@cin.JAC) > 0L ||
      any(is.finite(c(pt$lower[pt$free > 0], pt$upper[pt$free > 0])))
  ) {
    unsupported(
      "Inequality constraints and parameter bounds are not currently supported."
    )
  }
  thetapar <- template@Options$parameterization == "theta"
  if (
    !thetapar &&
      any(
        pt$free > 0 &
          pt$op == "~~" &
          pt$lhs == pt$rhs &
          pt$lhs %in% template@Data@ov.names[[1]][!numeric_items]
      )
  ) {
    unsupported(
      "Free residual variances require {.code parameterization = \"theta\"}."
    )
  }
  other <- pt$free > 0 & !(pt$op %in% c("=~", "~~", "|", "~", "~1", "~*~"))
  if (any(other)) {
    ops <- unique(pt$op[other])
    unsupported("Free {.code {ops}} parameters are not currently supported.")
  }

  # group data with 0-based categories
  X <- lapply(template@Data@X, function(x) {
    x[, !numeric_items] <- x[, !numeric_items] - 1
    x
  })
  G <- length(X)
  missing <- template@Options$missing
  if (!missing %in% c("listwise", "pairwise", "available.cases")) {
    unsupported(c(
      "{.code missing = {.val {missing}}} is not currently supported.",
      "i" = "Use {.val listwise}, {.val pairwise}, or {.val available.cases}."
    ))
  }
  # every category observed in every group
  nlev <- template@Data@ov$nlev[ov]
  has_empty_category <- any(vapply(
    X,
    function(x) {
      any(vapply(
        which(!numeric_items),
        function(j) !all((seq_len(nlev[j]) - 1) %in% x[, j]),
        logical(1)
      ))
    },
    logical(1)
  ))
  if (has_empty_category) {
    cli_abort(
      "Every category of every item must be observed at least once in every group.",
      class = "lavaanpl_invalid_data",
      call = NULL
    )
  }
  if (isTRUE(template@Model@ceq.simple.only)) {
    unsupported("{.code ceq.simple = TRUE} is not currently supported.")
  }
  if (length(template@Model@ceq.nonlinear.idx) > 0L) {
    unsupported("Nonlinear equality constraints are not currently supported.")
  }

  # data spec with weights and clusters
  weights <- NULL
  normalization <- template@Options$sampling.weights.normalization
  if (length(template@Data@sampling.weights) > 0L) {
    if (normalization == "none") {
      unsupported(
        "{.code sampling.weights.normalization = \"none\"} is not currently supported."
      )
    }
    weights <- unlist(template@Data@weights)
  }
  cluster <- if (isTRUE(template@Options$.clustered))
    unlist(lapply(template@Data@Lp, function(x) x$cluster.idx[[2]]))
  data_spec <- lavaanpl_data(
    Reduce(rbind, X),
    missing = missing,
    weights = weights,
    weights_type = template@Options$sampling.weights.type,
    cluster = cluster,
    group = if (G > 1L) {
      rep(template@Data@group.label, vapply(X, nrow, numeric(1)))
    },
    weights_normalization = if (normalization == "group") "group" else "total",
    x = if (length(ovx)) unname(Reduce(rbind, template@Data@eXo)),
    numeric = numeric_items
  )

  # one engine model per group, lavaan's free entries as NA
  inspected <- inspect_lavaan_groups(template, start)
  jac <- template@Model@ceq.JAC
  implied <- if (!thetapar) {
    kept <- inspected$kept_dummy_ov
    ifelse(numeric_items[kept] %in% FALSE, kept, NA)
  }
  models <- Map(
    function(free, est) {
      mask <- Map(function(f, e) unname(replace(e, f > 0, NA)), free, est)
      off <- lower.tri(free$psi)
      cov_con <- nrow(jac) > 0L &&
        any(jac[, free$psi[off][free$psi[off] > 0], drop = FALSE] != 0)
      lavaanpl_model(
        lambda = mask$lambda,
        psi = mask$psi,
        beta = mask$beta,
        theta = mask$theta,
        nu = as.vector(mask$nu),
        alpha = as.vector(mask$alpha),
        delta = if (!thetapar) as.vector(mask$delta),
        tau = as.vector(mask$tau),
        gamma = if (ncol(mask$gamma)) mask$gamma,
        kappa = if (ncol(mask$kappa)) mask$kappa,
        implied = implied,
        latcov = if (!all(free$psi[off] > 0) || cov_con) "direct" else "lkj",
        parameterization = template@Options$parameterization,
        numeric = numeric_items
      )
    },
    inspected$free,
    inspected$est
  )

  # lavaan free index per engine slot, then constraints on that map
  base_model <- lavaanpl_groups(models)
  lav_idx <- as.integer(unlist(
    Map(
      layout_values,
      models,
      inspected$free,
      MoreArgs = list(nthr = data_spec$nthr)
    ),
    use.names = FALSE
  ))
  constraints <- extract_lavaan_constraints(
    jac,
    template@Model@ceq.rhs,
    lav_idx,
    engine_constraint_types(base_model, data_spec$nthr)
  )
  unmapped <- setdiff(seq_len(template@Model@nx.free), lav_idx)
  if (length(unmapped)) {
    pars <- paste(pt$lhs, pt$op, pt$rhs)[match(unmapped, pt$free)]
    unsupported(
      "Free parameter{?s} {.code {pars}} {?is/are} not currently supported."
    )
  }
  model <- lavaanpl_groups(models, constraints)

  lavaan_map <- list(
    idx = lav_idx,
    n_free = template@Model@nx.free,
    names = names(lavaan::coef(template))
  )

  list(
    data = data_spec,
    model = model,
    start = if (!is.null(start)) matrices_to_vector(model, inspected$start),
    lavaan_map = lavaan_map
  )
}

# lavaan equality constraints (`ceq.JAC`, `ceq.rhs`) as engine `A`, `b`.
# @param jac lavaan `ceq.JAC`.
# @param rhs lavaan `ceq.rhs`.
# @param lav_idx lavaan free index per engine slot.
# @param eng_type Constraint type per engine slot.
extract_lavaan_constraints <- function(jac, rhs, lav_idx, eng_type) {
  if (nrow(jac) == 0L) return(NULL)
  pos <- match(seq_len(ncol(jac)), lav_idx)
  type <- eng_type[pos]
  A <- matrix(0, nrow(jac), length(lav_idx))
  b <- numeric(nrow(jac))
  for (r in seq_len(nrow(jac))) {
    nz <- which(jac[r, ] != 0)
    t <- type[nz]
    logt <- t %in% c("logsd", "logrsd", "logdelta")
    if (anyNA(pos[nz])) {
      unsupported(
        "Constraints on unsupported parameters are not currently supported."
      )
    }
    if (any(t == "psi") && any(t == "logsd")) {
      unsupported(
        "Constraints mixing latent covariances and variances are not currently supported."
      )
    }
    if (any(logt) && !(all(logt) && length(unique(t)) == 1L)) {
      unsupported(
        "Constraints mixing variances or scales with other parameters are not currently supported."
      )
    }
    # keep linear rows as is and transform variances and scales to log values or ratios
    if (!any(logt)) {
      A[r, pos[nz]] <- jac[r, nz]
      b[r] <- rhs[r]
    } else if (length(nz) == 1L) {
      val <- rhs[r] / jac[r, nz]
      if (!isTRUE(val > 0)) {
        cli_abort(
          "Fixed variances and scales must be positive.",
          class = "lavaanpl_invalid_model",
          call = NULL
        )
      }
      A[r, pos[nz]] <- 1
      b[r] <- log(val) / if (t == "logdelta") 1 else 2
    } else {
      k <- if (length(nz) == 2L && rhs[r] == 0) {
        -jac[r, nz[2]] / jac[r, nz[1]]
      } else {
        NA
      }
      if (!isTRUE(k > 0)) {
        unsupported(
          "Constraints on variances and scales must be equalities or ratios ({.code v1 == k*v2})."
        )
      }
      A[r, pos[nz]] <- c(1, -1)
      b[r] <- log(k) / if (t[1] == "logdelta") 1 else 2
    }
  }
  list(A = A, b = b)
}

# Per-group lavaan free and estimate matrices, terminal phantoms folded.
# @param template Unfitted lavaan object.
# @param start lavaan free-parameter vector, or NULL.
inspect_lavaan_groups <- function(template, start = NULL) {
  block <- rep(seq_along(template@Model@nmat), template@Model@nmat)
  # split GLIST by group
  by_group <- function(glist) unname(split(glist, block))
  free_raw <- by_group(Map(
    function(X, mi, xi) replace(matrix(0L, nrow(X), ncol(X)), mi, xi),
    template@Model@GLIST,
    template@Model@m.free.idx,
    template@Model@x.free.idx
  ))
  est_raw <- by_group(template@Model@GLIST)

  # phantom latents with no outgoing paths or covariances fold into items
  masks <- c(free_raw, est_raw)
  n_lv <- ncol(masks[[1L]]$lambda)
  beta_any <- Reduce(
    `+`,
    lapply(
      masks,
      function(x) {
        abs(if (is.null(x$beta)) diag(0, n_lv) else unclass(x$beta))
      }
    )
  )
  psi_any <- Reduce(`+`, lapply(masks, function(x) abs(unclass(x$psi))))
  dummy_lvs <- template@Model@ov.y.dummy.lv.idx[[1L]] %||% integer(0)
  dummy_ovs <- template@Model@ov.y.dummy.ov.idx[[1L]] %||% integer(0)
  terminal_lvs <- dummy_lvs[
    colSums(beta_any[, dummy_lvs, drop = FALSE]) == 0
  ]
  fold <- terminal_lvs[
    rowSums(psi_any[
      terminal_lvs,
      setdiff(seq_len(n_lv), terminal_lvs),
      drop = FALSE
    ]) ==
      0
  ]
  keep <- setdiff(seq_len(n_lv), fold)
  i <- dummy_ovs[match(fold, dummy_lvs)]

  # fold phantoms into lambda, kappa, theta and nu
  fold_group <- function(raw_group) {
    m <- lapply(raw_group, unclass)
    if (is.null(m$gamma)) m$gamma <- matrix(0, n_lv, 0)
    m$kappa <- matrix(0, nrow(m$lambda), ncol(m$gamma))
    if (length(fold)) {
      if (!is.null(m$beta)) m$lambda[i, keep] <- m$beta[fold, keep]
      m$kappa[i, ] <- m$gamma[fold, ]
      m$theta[i, i] <- m$psi[fold, fold]
      m$nu[i] <- ifelse(m$nu[i] != 0, m$nu[i], m$alpha[fold])
      m$lambda <- m$lambda[, keep, drop = FALSE]
      m$psi <- m$psi[keep, keep, drop = FALSE]
      m$beta <- m$beta[keep, keep, drop = FALSE]
      m$alpha <- m$alpha[keep, , drop = FALSE]
      m$gamma <- m$gamma[keep, , drop = FALSE]
    }
    m
  }

  list(
    free = lapply(free_raw, fold_group),
    est = lapply(est_raw, fold_group),
    start = if (!is.null(start)) {
      lapply(
        by_group(
          lavaan::lav_model_set_parameters(
            template@Model,
            as.numeric(start)
          )@GLIST
        ),
        fold_group
      )
    },
    kept_dummy_ov = dummy_ovs[match(keep, dummy_lvs)]
  )
}
