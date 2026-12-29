# Shared test helpers. Gate heavy models and upstream lavaan checks with
# at_home() so CRAN runs stay fast and free of direct slot accesses.

options(cli.num_colors = 1L)

lsat_model <- "eta =~ y1 + y2 + y3 + y4 + y5"

pl_val <- function(fit) {
  lavaan.pl:::cpp_pl(
    fit$parameter_vector,
    fit$model$models,
    fit$cpp_inputs
  )$pl
}

distance_in_se <- function(fit_sa, fit_pml) {
  se <- lavaan.pl:::compute_var(fit_pml)$se
  difference <- abs(
    lavaan.pl:::transform_parameters(
      fit_sa$model,
      fit_sa$parameter_vector,
      fit_sa$data$nthr
    ) -
      lavaan.pl:::transform_parameters(
        fit_pml$model,
        fit_pml$parameter_vector,
        fit_pml$data$nthr
      )
  )
  max((difference / se)[se > 0])
}

force_tables <- function(inputs, tables) {
  lapply(inputs, function(d) {
    d$TABLES <- tables
    d$FREQ <- if (tables) {
      lavaan.pl:::cpp_pairs_freq(d$Y, d$CAT, d$WEIGHTS, d$STRATUM)
    } else {
      numeric(0)
    }
    d
  })
}
