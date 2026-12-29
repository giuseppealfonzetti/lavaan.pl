# lavaan.pl: Fast Pairwise Likelihood Estimation for Latent Variable Models

Provides pairwise stochastic approximation and exact pairwise maximum
likelihood estimation for latent variable models with ordinal, numeric,
and mixed items.

## Main features

- [`pmlcfa()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md):
  Confirmatory Factor Analysis by pairwise likelihood.

- [`pmlsem()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md):
  Structural Equation Models by pairwise likelihood.

- [`pmlgrowth()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md):
  Latent Growth Curve models by pairwise likelihood.

- [`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md):
  General-purpose `lavaan`-style wrapper.

## Model specifications

Supports ordinal, numeric, and mixed indicators under `"QN"`, `"SA-QN"`,
and `"SA"` estimation via
[`lavaanpl_control()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_control.md),
including:

- Multiple groups and linear equality constraints

- Observed covariates (`conditional.x = TRUE`), sampling weights, and
  cluster-robust standard errors

- Missing data (`"listwise"`, `"pairwise"`, and `"available.cases"`)

## Methods for `lavaan.pl` objects

Fitted objects inherit from
[lavaan::lavaan](https://rdrr.io/pkg/lavaan/man/lavaan-class.html) (see
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)):

- Summaries and parameters:
  [`summary()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/summary.md),
  [`parameterEstimates()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/parameterEstimates.md),
  [`standardizedSolution()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/standardizedSolution.md),
  [`coef()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
  [`vcov()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)

- Fit assessment and inference:
  [`fitMeasures()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/fitMeasures.md),
  [`logLik()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/logLik.md),
  [`lavTestLRT()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavTestLRT.md),
  [`anova()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavTestLRT.md),
  [`lavScores()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavScores.md),
  [`bootstrapLavaan()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/bootstrapLavaan.md)

- Inspection and refitting:
  [`lavInspect()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavInspect.md),
  [`residuals()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/residuals.md),
  [`fitted()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
  [`predict()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
  [`update()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/update.md)

- Optimisation diagnostics:
  [`lavaanpl_diagnostics()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_diagnostics.md),
  [`plot.lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/plot.lavaan.pl.md)

## See also

Useful links:

- <https://giuseppealfonzetti.github.io/lavaan.pl/>

- Report bugs at
  <https://github.com/giuseppealfonzetti/lavaan.pl/issues>

## Author

**Maintainer**: Giuseppe Alfonzetti <giuseppe.alfonzetti@unipd.it>
([ORCID](https://orcid.org/0000-0002-6118-6553))

Authors:

- Giuseppe Alfonzetti <giuseppe.alfonzetti@unipd.it>
  ([ORCID](https://orcid.org/0000-0002-6118-6553))

- Haziq Jamil <haziq.jamil@gmail.com>
  ([ORCID](https://orcid.org/0000-0003-3298-1010))
