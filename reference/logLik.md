# Pairwise Log-Likelihood for `lavaan.pl` Models

Extract the pairwise log-likelihood from a fitted `lavaan.pl` model,
with the effective number of parameters \\\mathrm{tr}(H^{-1} J)\\ stored
as its `df` attribute so that
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) compute composite
likelihood information criteria (PL-AIC and PL-BIC).

## Usage

``` r
# S4 method for class 'lavaan.pl'
logLik(object, ...)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- ...:

  Currently unused.

## Value

An object of class `"logLik"` with attributes `df` (effective number of
parameters) and `nobs` (sample size).

## See also

[`fitMeasures()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/fitMeasures.md),
[`lavTestLRT()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavTestLRT.md),
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
logLik(fit)
#> 'log Lik.' -9943.223 (df=25.8908)
AIC(fit)
#> [1] 19938.23
BIC(fit)
#> [1] 20065.29
```
