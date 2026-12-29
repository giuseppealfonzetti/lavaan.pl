# Engine parameter vector layout, naming, and conversions between the engine
# parameter vector and per-group lavaan model matrices.

# Free-slot masks per block, in engine vector order.
# @param m Group model.
# @param nthr Number of thresholds.
parameter_layout <- function(m, nthr) {
  list(
    tau = rep(TRUE, nthr),
    lambda = is.na(m$lambda),
    corr = upper.tri(m$psi) & m$latcov != "none",
    logsd = is.na(diag(m$psi)),
    beta = is.na(m$beta),
    rescov = is.na(m$theta) & upper.tri(m$theta),
    nu = is.na(m$nu),
    alpha = is.na(m$alpha),
    scale = is.na(item_scales(m)),
    gamma = is.na(m$gamma),
    kappa = is.na(m$kappa)
  )
}

# Values of `mats` at the free slots, in engine vector order.
# @param m Group model.
# @param mats Group matrices, as from `vector_to_matrices()`.
# @param nthr Number of thresholds.
layout_values <- function(m, mats, nthr = length(mats$tau)) {
  layout <- parameter_layout(m, nthr)
  src <- list(
    tau = mats$tau %||% numeric(nthr),
    lambda = mats$lambda,
    corr = mats$psi,
    logsd = diag(mats$psi),
    beta = mats$beta,
    rescov = mats$theta,
    nu = mats$nu,
    alpha = mats$alpha,
    scale = ifelse(m$rsd, diag(mats$theta), mats$delta %||% 1),
    gamma = mats$gamma,
    kappa = mats$kappa
  )
  unlist(
    Map(function(s, mask) s[mask], src[names(layout)], layout),
    use.names = FALSE
  )
}

# Label the parameter block of each element of the engine parameter vector.
# @param model Group model or `lavaanpl_groups` model.
# @param nthr Number of thresholds.
parameter_blocks <- function(model, nthr) {
  if (inherits(model, "lavaanpl_groups"))
    return(unlist(lapply(model$models, parameter_blocks, nthr)))
  layout <- parameter_layout(model, nthr)
  rep(names(layout), vapply(layout, sum, integer(1)))
}

# Per-group indices in the concatenated engine parameter vector.
# @param model `lavaanpl_groups` model.
# @param nthr Number of thresholds.
group_param_slices <- function(model, nthr) {
  sizes <- lengths(lapply(model$models, parameter_blocks, nthr))
  split(seq_len(sum(sizes)), rep(seq_along(sizes), sizes))
}

# Constraint scale type per engine parameter slot (matching parameter_blocks
# order), distinguishing log-transformed variances ("logsd", "logrsd", "logdelta")
# and latent covariance representations ("psi" vs "eta").
# @param model Group model or `lavaanpl_groups` model.
# @param nthr Number of thresholds.
engine_constraint_types <- function(model, nthr) {
  if (inherits(model, "lavaanpl_groups")) {
    return(unlist(
      lapply(model$models, engine_constraint_types, nthr = nthr),
      use.names = FALSE
    ))
  }
  type <- parameter_blocks(model, nthr)
  type[type == "corr"] <- if (model$latcov == "direct") "psi" else "eta"
  type[type == "rescov"] <- "theta"
  type[type == "scale"] <- ifelse(
    model$rsd[parameter_layout(model, nthr)$scale],
    "logrsd",
    "logdelta"
  )
  type
}

# lavaan model matrix of each engine parameter slot.
# @param model Group model or `lavaanpl_groups` model.
# @param nthr Number of thresholds.
lavaan_blocks <- function(model, nthr) {
  type <- engine_constraint_types(model, nthr)
  map <- c(
    eta = "psi",
    logsd = "psi",
    logrsd = "theta",
    logdelta = "delta",
    kappa = "gamma"
  )
  ifelse(type %in% names(map), map[type], type)
}

# Residual standard deviations (theta / numeric) or delta (delta), NA if free.
# @param model Group model.
item_scales <- function(model) {
  ifelse(
    model$rsd,
    sqrt(diag(model$theta)),
    model$delta
  )
}

# (I - B)^-1 of a group's matrices, 0 x 0 without latents.
# @param par Group matrices.
inv_ib <- function(par) {
  if (length(par$beta)) solve(diag(nrow(par$beta)) - par$beta) else par$beta
}

# Names of the engine parameter vector entries.
# @param data `lavaanpl_data` object.
# @param model Group model or `lavaanpl_groups` model.
parameter_names <- function(data, model) {
  stopifnot(
    inherits(data, "lavaanpl_data"),
    inherits(model, c("lavaanpl_model", "lavaanpl_groups"))
  )
  if (inherits(model, "lavaanpl_groups")) {
    return(unlist(lapply(seq_len(model$ngroups), function(g) {
      paste0(
        parameter_names(data, model$models[[g]]),
        if (g > 1) paste0(".g", g)
      )
    })))
  }
  nthr <- data$nthr
  # matrix cells of the free slots, thresholds named per item
  cells <- lapply(parameter_layout(model, nthr)[-1], function(mask) {
    if (is.matrix(mask)) {
      sprintf("[%d,%d]", row(mask)[mask], col(mask)[mask])
    } else {
      sprintf("[%d]", which(mask))
    }
  })
  paste0(
    engine_constraint_types(model, nthr),
    c(
      unlist(lapply(
        seq_len(data$p),
        function(i) sprintf("[%d,%d]", i, seq_len(data$cat[i] - 1))
      )),
      unlist(cells)
    )
  )
}

# Convert between the engine parameter vector and per-group lavaan matrices.
# @param model Group model or `lavaanpl_groups` model.
# @param parameter_vector Engine parameter vector.
# @param nthr Number of thresholds.
vector_to_matrices <- function(model, parameter_vector, nthr) {
  stopifnot(
    inherits(model, c("lavaanpl_model", "lavaanpl_groups")),
    is.numeric(parameter_vector)
  )
  grouped <- inherits(model, "lavaanpl_groups")
  models <- if (grouped) model$models else list(model)
  out <- cpp_vector_to_matrices(parameter_vector, models, nthr)
  if (grouped) out else out[[1]]
}

# TRUE when every direct-covariance group has a positive definite Psi.
# @param model `lavaanpl_groups` model.
# @param vector Engine parameter vector.
# @param nthr Number of thresholds.
is_psi_pd <- function(model, vector, nthr) {
  direct <- vapply(model$models, function(x) x$latcov == "direct", logical(1))
  if (!any(direct)) {
    return(TRUE)
  }
  mats <- vector_to_matrices(model, vector, nthr)[direct]
  !inherits(
    try(for (par in mats) chol(par$psi), silent = TRUE),
    "try-error"
  )
}

# Inverse of vector_to_matrices().
# @param model Group model or `lavaanpl_groups` model.
# @param matrices Group matrices, or a list of them per group.
matrices_to_vector <- function(model, matrices) {
  stopifnot(inherits(model, c("lavaanpl_model", "lavaanpl_groups")))
  if (inherits(model, "lavaanpl_groups"))
    return(unlist(
      Map(matrices_to_vector, model$models, matrices),
      use.names = FALSE
    ))
  nthr <- length(matrices$tau)
  b <- parameter_blocks(model, nthr)
  v <- layout_values(model, matrices, nthr)
  # lkj correlations, then log sds and log scales
  if (model$latcov == "lkj" && model$q > 1)
    v[b == "corr"] <- cpp_lkj_inv(stats::cov2cor(matrices$psi))
  v[b == "logsd"] <- log(sqrt(v[b == "logsd"]))
  v[b == "scale"] <- log(ifelse(
    model$rsd[parameter_layout(model, nthr)$scale],
    sqrt(v[b == "scale"]),
    v[b == "scale"]
  ))
  v
}
