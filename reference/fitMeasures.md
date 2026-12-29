# Fit Measures for `lavaan.pl` Models

Extract goodness-of-fit measures and composite-likelihood information
criteria (`logl`, `efp`, `pl_aic`, `pl_bic`) from a fitted `lavaan.pl`
model.

## Usage

``` r
# S4 method for class 'lavaan.pl'
fitMeasures(object, fit.measures = "all", ..., fit_measures = fit.measures)

# S4 method for class 'lavaan.pl'
fitmeasures(object, fit.measures = "all", ..., fit_measures = fit.measures)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- fit.measures, fit_measures:

  Character vector of fit measures to compute, or `"all"` / `"default"`.

- ...:

  Additional arguments passed to
  [`lavaan::fitMeasures()`](https://rdrr.io/pkg/lavaan/man/fitMeasures.html).

## Value

A named numeric vector of class `c("lavaan.vector", "numeric")`.

## See also

[`logLik()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/logLik.md),
[`lavTestLRT()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavTestLRT.md),
[`summary()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/summary.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
fitMeasures(fit, c("chisq.scaled", "df.scaled", "pvalue.scaled", "pl_aic", "pl_bic"))
#>  chisq.scaled     df.scaled pvalue.scaled        pl_aic        pl_bic 
#>         8.705         8.706         0.436     19938.227     20065.292 
```
