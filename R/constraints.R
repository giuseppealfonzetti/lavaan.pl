# Reduce linear equality constraints A %*% theta = b to free-space mapping
# theta = K x + c.
# @param model `lavaanpl_groups` model.
# @param nthr Total number of thresholds.
lincon <- function(model, nthr) {
  models <- model$models
  block <- parameter_blocks(model, nthr)
  cols <- group_param_slices(model, nthr)
  dg <- lengths(cols)
  d <- sum(dg)
  direct <- rep(
    vapply(models, function(x) x$latcov == "direct", logical(1)),
    dg
  )
  # user constraints as one A, b over the vector.
  cons <- model$constraints
  A <- matrix(0, 0, d)
  b <- numeric(0)
  if (!is.null(cons) && nrow(cons$A) > 0) {
    if (ncol(cons$A) != d) {
      cli_abort(
        "{.code constraints$A} must have one column per parameter ({d}), in the order of {.fn parameter_names}.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
    A <- rbind(A, unname(cons$A))
    b <- c(b, cons$b)
  }
  # Fixed thresholds and direct correlations become single-parameter rows.
  fixed <- do.call(
    rbind,
    Map(
      function(m, pos) {
        tau <- if (is.null(m$tau)) rep(NA, nthr) else m$tau
        if (length(tau) != nthr) {
          cli_abort(
            "{.arg tau} must have one element per threshold ({nthr}).",
            class = "lavaanpl_invalid_model",
            call = NULL
          )
        }
        value <- c(tau, if (m$latcov == "direct") m$psi[upper.tri(m$psi)])
        at <- pos[
          block[pos] == "tau" | (m$latcov == "direct" & block[pos] == "corr")
        ]
        cbind(at, value)[!is.na(value), , drop = FALSE]
      },
      models,
      cols
    )
  )
  if (nrow(fixed) > 0) {
    Af <- matrix(0, nrow(fixed), d)
    Af[cbind(seq_len(nrow(fixed)), fixed[, 1])] <- 1
    A <- rbind(A, Af)
    b <- c(b, fixed[, 2])
  }
  constrained_cols <- colSums(A != 0) > 0
  # reject constraints the engine's parameter blocks cannot represent.
  for (r in seq_len(nrow(A))) {
    nz <- which(A[r, ] != 0)
    if (!length(nz)) {
      next
    }
    if (any(block[nz] == "corr" & !direct[nz])) {
      cli_abort(
        "Constraints on the latent correlations require {.code latcov = \"direct\"}.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
    blk <- unique(block[nz])
    if (length(blk) > 1 && any(blk %in% c("tau", "logsd", "scale"))) {
      cli_abort(
        "Constraints on thresholds, latent log standard deviations or log scales must not involve other parameters.",
        class = "lavaanpl_invalid_model",
        call = NULL
      )
    }
  }
  # Gauss-Jordan, partial pivoting. Pivot columns become dependent parameters.
  piv <- integer(0)
  for (j in seq_len(d)) {
    r <- length(piv) + 1
    if (r > nrow(A)) {
      break
    }
    i <- r - 1 + which.max(abs(A[r:nrow(A), j]))
    if (abs(A[i, j]) < 1e-10) {
      next
    }
    A[c(r, i), ] <- A[c(i, r), ]
    b[c(r, i)] <- b[c(i, r)]
    b[r] <- b[r] / A[r, j]
    A[r, ] <- A[r, ] / A[r, j]
    b[-r] <- b[-r] - A[-r, j] * b[r]
    A[-r, ] <- A[-r, , drop = FALSE] - outer(A[-r, j], A[r, ])
    piv <- c(piv, j)
  }
  rem <- setdiff(seq_len(nrow(A)), seq_along(piv))
  if (length(rem) && any(abs(b[rem]) > 1e-8)) {
    cli_abort(
      "Constraints are inconsistent.",
      class = "lavaanpl_invalid_model",
      call = NULL
    )
  }
  # Free parameters map to themselves and dependent ones come from the RREF rows.
  free_idx <- setdiff(seq_len(d), piv)
  K <- matrix(0, d, length(free_idx))
  K[cbind(free_idx, seq_along(free_idx))] <- 1
  K[piv, ] <- -A[seq_along(piv), free_idx, drop = FALSE]
  cvec <- rep(0, d)
  cvec[piv] <- b[seq_along(piv)]
  list(
    K = K,
    c = cvec,
    free_idx = free_idx,
    is_identity = !length(piv),
    constrained_cols = constrained_cols
  )
}

# map free parameters x to the full engine vector. theta = K x + c.
# @param lc Output of `lincon()`.
# @param x Free parameter vector.
expand_free_vector <- function(lc, x) {
  if (isTRUE(lc$is_identity)) as.numeric(x) else as.vector(lc$K %*% x + lc$c)
}

# least-squares free coordinates of a full vector. x = (K'K)^-1 K'(v - c).
# @param lc Output of `lincon()`.
# @param vector Full engine vector.
free_coordinates <- function(lc, vector) {
  if (isTRUE(lc$is_identity)) {
    vector
  } else {
    as.vector(solve(crossprod(lc$K), crossprod(lc$K, vector - lc$c)))
  }
}

# chain rule for a full-vector gradient onto the free parameters. K' g.
# @param lc Output of `lincon()`.
# @param grad Gradient over the full engine vector.
project_gradient <- function(lc, grad) {
  if (isTRUE(lc$is_identity)) {
    as.numeric(grad)
  } else {
    as.vector(crossprod(lc$K, grad))
  }
}

# project a full-vector H, J or pair-variance matrix onto free space. K' M K.
# @param lc Output of `lincon()`.
# @param M Square matrix over the full engine vector.
project_symmetric <- function(lc, M) {
  if (isTRUE(lc$is_identity)) M else crossprod(lc$K, M %*% lc$K)
}

# chain rule for a Jacobian in the full engine vector onto free space. J K.
# @param lc Output of `lincon()`.
# @param J Jacobian with columns over the full engine vector.
project_jacobian <- function(lc, J) {
  if (isTRUE(lc$is_identity)) J else J %*% lc$K
}
