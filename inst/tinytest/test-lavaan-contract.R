# Exported lavaan functions, S4 slots, and list fields used by lavaan.pl.
# A failure names the part changed by a new lavaan version. Runs off CRAN
# and against lavaan development builds.
if (!at_home()) {
  exit_file("lavaan contract checks skipped on CRAN")
}

# Slots that R/ reads or writes, by lavaan class. Update these lists when R/
# uses a new slot. The last check scans the package namespace against them.
contract_slots <- list(
  lavaan = c(
    "Data",
    "Fit",
    "Model",
    "Options",
    "ParTable",
    "SampleStats",
    "baseline",
    "boot",
    "call",
    "external",
    "h1",
    "implied",
    "loglik",
    "optim",
    "pta",
    "test",
    "timing",
    "vcov",
    "version"
  ),
  lavModel = c(
    "GLIST",
    "ceq.JAC",
    "ceq.nonlinear.idx",
    "ceq.rhs",
    "ceq.simple.only",
    "cin.JAC",
    "conditional.x",
    "m.free.idx",
    "nmat",
    "nx.free",
    "ov.y.dummy.lv.idx",
    "ov.y.dummy.ov.idx",
    "x.free.idx"
  ),
  lavData = c(
    "Lp",
    "Mp",
    "X",
    "case.idx",
    "cluster",
    "eXo",
    "group",
    "group.label",
    "ngroups",
    "nlevels",
    "nobs",
    "norig",
    "ov",
    "ov.names",
    "sampling.weights",
    "weights"
  ),
  lavSampleStats = c(
    "cov",
    "res.cov",
    "res.th",
    "th"
  ),
  Fit = c(
    "Mu.hat",
    "Sigma.hat",
    "TH",
    "converged",
    "est",
    "fx",
    "fx.group",
    "iterations",
    "logl",
    "logl.group",
    "npar",
    "se",
    "test",
    "x"
  )
)

contract_fields <- list(
  Options = c(
    ".clustered",
    "bootstrap",
    "check.post",
    "conditional.x",
    "do.fit",
    "estimator.args",
    "fixed.x",
    "h1.information",
    "information",
    "iseed",
    "missing",
    "observed.information",
    "optim.dx.tol",
    "optim.method",
    "parameterization",
    "sampling.weights.normalization",
    "sampling.weights.type",
    "se",
    "test"
  ),
  optim = c(
    "converged",
    "dx",
    "fx",
    "fx.group",
    "iterations",
    "logl",
    "logl.group",
    "npar",
    "x"
  ),
  test = c("standard", "mean.var.adjusted"),
  test.standard = c("test", "stat", "stat.group", "df", "refdistr", "pvalue"),
  test.mean.var.adjusted = c(
    "test",
    "stat",
    "stat.group",
    "df",
    "pvalue",
    "scaling.factor",
    "scaled.test.stat",
    "scaled.test",
    "label",
    "shift.parameter",
    "trace.UGamma",
    "trace.UGamma4",
    "trace.UGamma2",
    "UGamma.eigenvalues"
  ),
  baseline = "test",
  baseline.test = c("standard", "mean.var.adjusted")
)

contract_functions <- c(
  "bootstrapLavaan",
  "cfa",
  "coef",
  "fitMeasures",
  "fitted",
  "fitted.values",
  "growth",
  "inspect",
  "lavInspect",
  "lavNames",
  "lavOptions",
  "lavParseModelString",
  "lavScores",
  "lavTech",
  "lavTestLRT",
  "lav_model_get_parameters",
  "lav_model_implied",
  "lav_model_set_parameters",
  "lav_model_vcov_se",
  "lavaan",
  "nobs",
  "parTable",
  "parameterEstimates",
  "predict",
  "residuals",
  "sem",
  "standardizedSolution",
  "summary",
  "vcov"
)

#### lavaan exports every function that lavaan.pl calls ####
local({
  missing_fns <- setdiff(contract_functions, getNamespaceExports("lavaan"))
  expect_identical(missing_fns, character(0))
})

#### lavaan's S4 classes have every slot that lavaan.pl uses ####
local({
  for (cls in names(contract_slots)) {
    missing_slots <- setdiff(contract_slots[[cls]], methods::slotNames(cls))
    expect_identical(missing_slots, character(0), info = cls)
  }
})

#### A fitted lavaan object has the list fields and helpers lavaan.pl uses ####
local({
  fit_lav <- lavaan::cfa(
    "eta =~ y1 + y2 + y3 + y4 + y5",
    data = LSAT,
    ordered = TRUE,
    std.lv = TRUE,
    estimator = "PML",
    do.fit = FALSE
  )
  expect_true("names" %in% names(fit_lav@pta))
  expect_true("total" %in% names(fit_lav@timing))

  x <- lavaan::lav_model_get_parameters(fit_lav@Model)
  expect_equal(length(x), fit_lav@Model@nx.free)
  m <- lavaan::lav_model_set_parameters(fit_lav@Model, x)
  expect_equal(lavaan::lav_model_get_parameters(m), x)
  imp <- lavaan::lav_model_implied(m)
  expect_true(all(c("cov", "th") %in% names(imp)))
  expect_equal(dim(imp$cov[[1L]]), c(5L, 5L))
  expect_equal(lavaan::lav_model_get_parameters(m, m@GLIST), x)
})

#### A fitted lavaan PML object has every list field lavaan.pl uses ####
local({
  fit_lav <- lavaan::cfa(
    "eta =~ y1 + y2 + y3 + y4 + y5",
    data = LSAT,
    ordered = TRUE,
    std.lv = TRUE,
    estimator = "PML"
  )
  have <- list(
    Options = names(fit_lav@Options),
    optim = names(fit_lav@optim),
    test = names(fit_lav@test),
    test.standard = names(fit_lav@test$standard),
    test.mean.var.adjusted = names(fit_lav@test$mean.var.adjusted),
    baseline = names(fit_lav@baseline),
    baseline.test = names(fit_lav@baseline$test)
  )
  for (el in names(contract_fields)) {
    expect_identical(
      setdiff(contract_fields[[el]], have[[el]]),
      character(0),
      info = el
    )
  }
})

#### The lists above cover every slot, list field, and lavaan call in the package ####
local({
  ns <- asNamespace("lavaan.pl")
  slot_class <- c(
    Model = "lavModel",
    Data = "lavData",
    SampleStats = "lavSampleStats",
    Fit = "Fit"
  )
  collect_fns <- function(env) {
    out <- list()
    for (nm in ls(env, all.names = TRUE)) {
      obj <- get(nm, envir = env, inherits = FALSE)
      if (is.function(obj)) {
        out[[length(out) + 1L]] <- obj
      } else if (is.environment(obj) && startsWith(nm, ".__T__")) {
        out <- c(out, collect_fns(obj))
      }
    }
    out
  }
  is_set_params <- function(e) {
    is.call(e) &&
      (identical(e[[1L]], as.symbol("lav_model_set_parameters")) ||
        (is.call(e[[1L]]) &&
          identical(e[[1L]][[1L]], as.symbol("::")) &&
          identical(e[[1L]][[3L]], as.symbol("lav_model_set_parameters"))))
  }

  used_slots <- character()
  used_options <- character()
  used_optim <- character()
  used_fns <- character()

  for (fn in collect_fns(ns)) {
    aliases <- character()
    walk <- function(e) {
      if (!is.call(e)) {
        return()
      }
      op <- e[[1L]]
      if (
        is.symbol(op) &&
          as.character(op) %in% c("<-", "=") &&
          is.symbol(e[[2L]])
      ) {
        rhs <- e[[3L]]
        if (is.call(rhs) && identical(rhs[[1L]], as.symbol("@"))) {
          s <- as.character(rhs[[3L]])
          if (s %in% names(slot_class)) {
            aliases[[as.character(e[[2L]])]] <<- slot_class[[s]]
          }
        } else if (is_set_params(rhs)) {
          aliases[[as.character(e[[2L]])]] <<- "lavModel"
        }
      }
      if (
        identical(op, as.symbol("::")) &&
          identical(e[[2L]], as.symbol("lavaan"))
      ) {
        used_fns <<- c(used_fns, as.character(e[[3L]]))
      }
      if (
        identical(op, as.symbol("$")) &&
          is.call(e[[2L]]) &&
          identical(e[[2L]][[1L]], as.symbol("@"))
      ) {
        s <- as.character(e[[2L]][[3L]])
        if (identical(s, "Options")) {
          used_options <<- c(used_options, as.character(e[[3L]]))
        } else if (identical(s, "optim")) {
          used_optim <<- c(used_optim, as.character(e[[3L]]))
        }
      }
      if (identical(op, as.symbol("@"))) {
        lhs <- e[[2L]]
        while (is.call(lhs) && identical(lhs[[1L]], as.symbol("("))) {
          lhs <- lhs[[2L]]
        }
        cls <- if (is.call(lhs) && identical(lhs[[1L]], as.symbol("@"))) {
          parent <- as.character(lhs[[3L]])
          if (parent %in% names(slot_class)) slot_class[[parent]] else "?"
        } else if (is_set_params(lhs)) {
          "lavModel"
        } else if (is.symbol(lhs) && as.character(lhs) %in% names(aliases)) {
          aliases[[as.character(lhs)]]
        } else {
          "lavaan"
        }
        used_slots <<- c(used_slots, paste0(cls, "@", as.character(e[[3L]])))
      }
      for (i in seq_along(e)[-1L]) {
        if (is.call(e[[i]])) {
          walk(e[[i]])
        }
      }
    }
    walk(body(fn))
  }

  known <- unlist(lapply(names(contract_slots), function(cls) {
    paste0(cls, "@", contract_slots[[cls]])
  }))
  expect_true(length(used_slots) > 0L)
  expect_identical(setdiff(unique(used_slots), known), character(0))
  expect_identical(
    setdiff(unique(used_options), contract_fields$Options),
    character(0)
  )
  expect_identical(
    setdiff(unique(used_optim), contract_fields$optim),
    character(0)
  )
  expect_identical(
    setdiff(unique(used_fns), contract_functions),
    character(0)
  )
})
