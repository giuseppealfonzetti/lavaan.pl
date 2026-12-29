source("fixtures/helpers.R", local = TRUE)

#### update() refits from the caller's frame and handles add, evaluate, spellings, and drops ####
local({
  items <- LSAT[1:500, ]
  syntax <- lsat_model
  fit <- pmlcfa(syntax, items, std.lv = TRUE, test = "none")
  refit <- update(fit, se = "none")
  expect_inherits(refit, "lavaan.pl")
  expect_identical(lavInspect(refit, "options")$se, "none")
  expect_identical(lavInspect(refit, "options")$std.lv, TRUE)
  expect_equal(nobs(refit), 500L)
  expect_equal(length(coef(update(fit, model = "eta =~ y1 + y2 + y3 + y4"))), 8)
  expect_equal(length(coef(update(fit, "eta =~ y1 + y2 + y3 + y4"))), 8)

  added <- update(fit, add = "y1 ~~ y2")
  expect_equal(
    coef(added),
    coef(pmlcfa(
      paste(syntax, "y1 ~~ y2", sep = "\n"),
      items,
      std.lv = TRUE,
      test = "none"
    ))
  )

  eq_fit <- update(fit, "eta =~ a*y1 + a*y2 + y3 + y4 + y5")
  expect_equal(unname(coef(eq_fit)["eta=~y1"]), unname(coef(eq_fit)["eta=~y2"]))
  expect_equal(
    get_lavaanpl_internal(eq_fit, "dims")$npar,
    get_lavaanpl_internal(fit, "dims")$npar - 1L
  )

  cl <- update(fit, se = "none", evaluate = FALSE)
  expect_true(is.call(cl))
  expect_identical(cl$se, "none")

  refit_marker <- update(fit, std_lv = FALSE, se = "none")
  expect_false(lavInspect(refit_marker, "options")$std.lv)

  refit_drop <- update(fit, std.lv = NULL, se = "none")
  expect_false(lavInspect(refit_drop, "options")$std.lv)
})

#### update() catches missing objects, compound extraction, null call, and parameter-table add ####
local({
  df <- LSAT[1:400, ]
  fit <- pmlcfa(lsat_model, df, std.lv = TRUE, do.fit = FALSE)
  rm(df)
  expect_error(
    update(fit, se = "none"),
    "cannot find",
    class = "lavaanpl_update"
  )
  refit <- update(fit, data = LSAT[1:400, ], se = "none", do.fit = TRUE)
  expect_inherits(refit, "lavaan.pl")

  lst <- list(d = LSAT[1:400, ])
  fit_lst <- pmlcfa(lsat_model, lst$d, std.lv = TRUE, do.fit = FALSE)
  rm(lst)
  expect_error(
    update(fit_lst, se = "none"),
    "cannot find.*lst",
    class = "lavaanpl_update"
  )

  mod_var <- lsat_model
  fit_mod <- pmlcfa(mod_var, LSAT[1:400, ], std.lv = TRUE, do.fit = FALSE)
  rm(mod_var)
  expect_error(
    update(fit_mod, add = "y1 ~~ y2", evaluate = FALSE),
    "cannot find.*mod_var",
    class = "lavaanpl_update"
  )

  fit_nocall <- fit
  slot(fit_nocall, "call", check = FALSE) <- NULL
  expect_error(
    update(fit_nocall, se = "none"),
    "did not record its call",
    class = "lavaanpl_update"
  )

  pt <- lavaan::parTable(refit)
  fit_pt <- pmlcfa(pt, LSAT[1:400, ], std.lv = TRUE, do.fit = FALSE)
  expect_error(
    update(fit_pt, add = "y1 ~~ y2"),
    "parameter table",
    class = "lavaanpl_update"
  )

  fit_s <- pmlcfa(
    lsat_model,
    LSAT[1:400, ],
    std.lv = TRUE,
    silent = TRUE,
    do.fit = FALSE
  )
  cl_v <- update(fit_s, verbose = TRUE, evaluate = FALSE)
  expect_true(isTRUE(cl_v$verbose))
  expect_null(cl_v$silent)

  fit_v <- suppressMessages(pmlcfa(
    lsat_model,
    LSAT[1:400, ],
    std.lv = TRUE,
    verbose = TRUE,
    do.fit = FALSE
  ))
  cl_s <- update(fit_v, silent = TRUE, evaluate = FALSE)
  expect_true(isTRUE(cl_s$silent))
  expect_null(cl_s$verbose)
})

#### start = a fit or a parameter table warm-starts the optimiser ####
local({
  fit <- pmlcfa(lsat_model, LSAT, std.lv = TRUE, test = "none")
  neval <- function(x) get_lavaanpl_internal(x)$num_fit$info[["neval"]]
  for (label in c("fit", "parTable")) {
    start_obj <- if (label == "fit") fit else lavaan::parTable(fit)
    warm <- pmlcfa(
      lsat_model,
      LSAT,
      std.lv = TRUE,
      test = "none",
      start = start_obj
    )
    expect_equal(coef(warm), coef(fit), tolerance = 1e-6, info = label)
    expect_true(neval(warm) < neval(fit), info = label)
  }
  nested <- paste(lsat_model, "y1 ~~ y2", sep = "\n")
  cold <- update(fit, model = nested)
  warm <- update(fit, model = nested, start = fit)
  expect_equal(coef(warm), coef(cold), tolerance = 1e-4)
  expect_true(neval(warm) < neval(cold))
})
