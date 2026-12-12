# The parts of lavaan that lavaan.pl relies on: the exported functions it calls,
# the slots it reads or writes, and the list fields inside them. A failure
# here names the part that a new lavaan version changed. These checks run off
# CRAN only (and in CI against lavaan's development version).
if (!at_home()) {
  exit_file("lavaan contract checks skipped on CRAN")
}

# Slots that R/ reads or writes, by lavaan class. Update these lists when R/
# uses a new slot: the last check scans R/*.R against them.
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
    "ngroups",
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
    "ngroups",
    "nobs",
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
    "baseline",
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
  "lavMatrixRepresentation",
  "lavNames",
  "lavOptions",
  "lavScores",
  "lavTech",
  "lavTestLRT",
  "lav_model_get_parameters",
  "lav_model_implied",
  "lav_model_set_parameters",
  "lav_model_vcov_se",
  "lavaan",
  "lavaanify",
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
  expect_true(all(
    c("se", "test", "information", "parameterization") %in%
      names(fit_lav@Options)
  ))

  x <- lavaan::lav_model_get_parameters(fit_lav@Model)
  expect_equal(length(x), fit_lav@Model@nx.free)
  m <- lavaan::lav_model_set_parameters(fit_lav@Model, x)
  expect_equal(lavaan::lav_model_get_parameters(m), x)
  imp <- lavaan::lav_model_implied(m)
  expect_true(all(c("cov", "th") %in% names(imp)))
  expect_equal(dim(imp$cov[[1L]]), c(5L, 5L))
  expect_equal(lavaan::lav_model_get_parameters(m, m@GLIST), x)
  rep <- lavaan::lavMatrixRepresentation(lavaan::parTable(fit_lav))
  expect_true(all(c("mat", "row", "col", "block") %in% names(rep)))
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

#### The lists above cover every slot and list field used in R/, per class ####
local({
  src_candidates <- c(
    file.path("..", "..", "R"),
    file.path(".", "R")
  )
  src <- src_candidates[dir.exists(src_candidates)][1L]
  if (!is.na(src)) {
    files <- list.files(src, "[.]R$", full.names = TRUE)
    code <- unlist(lapply(files, function(f) sub("#.*$", "", readLines(f))))
    name <- "[A-Za-z_.][A-Za-z0-9_.]*"
    chains <- unlist(regmatches(
      code,
      gregexpr(paste0("(", name, "|[)])(@", name, ")+"), code)
    ))
    first_class <- c(d = "lavData", ")" = "lavModel")
    slot_class <- c(
      Model = "lavModel",
      Data = "lavData",
      SampleStats = "lavSampleStats",
      Fit = "Fit"
    )
    used <- character()
    for (chain in chains) {
      parts <- strsplit(chain, "@", fixed = TRUE)[[1L]]
      cls <- if (parts[1L] %in% names(first_class)) {
        first_class[[parts[1L]]]
      } else {
        "lavaan"
      }
      for (slot in parts[-1L]) {
        used <- c(used, paste0(cls, "@", slot))
        cls <- if (slot %in% names(slot_class)) slot_class[[slot]] else "?"
      }
    }
    known <- unlist(lapply(names(contract_slots), function(cls) {
      paste0(cls, "@", contract_slots[[cls]])
    }))
    expect_identical(setdiff(unique(used), known), character(0))

    fields <- function(slot) {
      hits <- regmatches(
        code,
        gregexpr(paste0("@", slot, "[$]", name), code)
      )
      unique(sub(paste0("^@", slot, "[$]"), "", unlist(hits)))
    }
    expect_identical(
      setdiff(fields("Options"), contract_fields$Options),
      character(0)
    )
    expect_identical(
      setdiff(fields("optim"), contract_fields$optim),
      character(0)
    )
  }
})
