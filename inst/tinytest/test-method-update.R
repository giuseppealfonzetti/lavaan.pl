#### update() refits from the caller's frame ####
local({
  items <- LSAT[1:500, ]
  syntax <- "eta =~ y1 + y2 + y3 + y4 + y5"
  fit <- pmlcfa(syntax, items, std.lv = TRUE)
  refit <- update(fit, se = "none")
  expect_inherits(refit, "lavaan.pl")
  expect_identical(lavaan::lavInspect(refit, "options")$se, "none")
  expect_identical(lavaan::lavInspect(refit, "options")$std.lv, TRUE)
  expect_equal(lavaan::nobs(refit), 500L)
  expect_equal(length(coef(update(fit, model = "eta =~ y1 + y2 + y3 + y4"))), 8)
  expect_equal(length(coef(update(fit, "eta =~ y1 + y2 + y3 + y4"))), 8)
  added <- update(fit, add = "y1 ~~ y2")
  expect_equal(
    coef(added),
    coef(pmlcfa(paste(syntax, "y1 ~~ y2", sep = "\n"), items, std.lv = TRUE))
  )

  # evaluate = FALSE returns the call without fitting
  cl <- update(fit, se = "none", evaluate = FALSE)
  expect_true(is.call(cl))
  expect_identical(cl$se, "none")

  # Alternate dot/snake spellings replace the recorded argument cleanly
  refit_marker <- update(fit, std_lv = FALSE, se = "none")
  expect_false(lavaan::lavInspect(refit_marker, "options")$std.lv)

  # arg = NULL drops the recorded argument (reverting std.lv to default FALSE)
  refit_drop <- update(fit, std.lv = NULL, se = "none")
  expect_false(lavaan::lavInspect(refit_drop, "options")$std.lv)
})

#### update() catches missing objects and parameter-table add ####
local({
  df <- LSAT[1:400, ]
  fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", df, std.lv = TRUE, se = "none")
  rm(df)
  # Even though stats::df exists as a function, update() treats it as missing
  expect_error(update(fit, se = "none"), "cannot find")
  # Providing `data` explicitly succeeds
  refit <- update(fit, data = LSAT[1:400, ], se = "none")
  expect_inherits(refit, "lavaan.pl")

  pt <- lavaan::parTable(fit)
  fit_pt <- pmlcfa(pt, LSAT[1:400, ], std.lv = TRUE, se = "none")
  expect_error(update(fit_pt, add = "y1 ~~ y2"), "parameter table")
  expect_true(
    "lavaanpl_update" %in%
      tryCatch(update(fit_pt, add = "y1 ~~ y2"), error = function(e) class(e))
  )

  # Switching between silent = TRUE and verbose = TRUE drops the conflicting arg
  fit_s <- pmlcfa(
    "eta =~ y1 + y2 + y3 + y4 + y5",
    LSAT[1:400, ],
    std.lv = TRUE,
    se = "none",
    silent = TRUE
  )
  cl_v <- update(fit_s, verbose = TRUE, evaluate = FALSE)
  expect_true(isTRUE(cl_v$verbose))
  expect_null(cl_v$silent)
  fit_v <- suppressMessages(pmlcfa(
    "eta =~ y1 + y2 + y3 + y4 + y5",
    LSAT[1:400, ],
    std.lv = TRUE,
    se = "none",
    verbose = TRUE
  ))
  cl_s <- update(fit_v, silent = TRUE, evaluate = FALSE)
  expect_true(isTRUE(cl_s$silent))
  expect_null(cl_s$verbose)
})

#### start = a fit or a parameter table warm-starts the optimiser ####
local({
  syntax <- "eta =~ y1 + y2 + y3 + y4 + y5"
  fit <- pmlcfa(syntax, LSAT, std.lv = TRUE, test = "none")
  neval <- function(x) get_lavaanpl_internal(x)$num_fit$info[["neval"]]
  for (start in list(fit, lavaan::parTable(fit))) {
    warm <- pmlcfa(syntax, LSAT, std.lv = TRUE, test = "none", start = start)
    expect_equal(coef(warm), coef(fit), tolerance = 1e-6)
    expect_true(neval(warm) < neval(fit))
  }
  nested <- paste(syntax, "y1 ~~ y2", sep = "\n")
  cold <- update(fit, model = nested)
  warm <- update(fit, model = nested, start = fit)
  expect_equal(coef(warm), coef(cold), tolerance = 1e-4)
  expect_true(neval(warm) < neval(cold))
})
