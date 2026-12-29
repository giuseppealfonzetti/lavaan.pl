# Diagnostics of the optimisation

Diagnostics of the optimisation

## Usage

``` r
lavaanpl_diagnostics(object)

# S3 method for class 'lavaanpl_diagnostics'
print(x, ...)
```

## Arguments

- object:

  A `lavaan.pl` object from
  [`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md).

- x:

  A `lavaanpl_diagnostics` object.

- ...:

  Ignored.

## Value

An object of class `lavaanpl_diagnostics`.

## See also

[`plot.lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/plot.lavaan.pl.md),
[`lavaanpl_control()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_control.md)

## Examples

``` r
fit <- pmlcfa(
  "eta =~ y1 + y2 + y3 + y4 + y5",
  LSAT,
  std.lv = TRUE,
  control = lavaanpl_control("SA")
)
lavaanpl_diagnostics(fit)
#> SA fit: converged (0.00546 s) 
#> 
#>              phase iterations passes  seconds
#>  Burn-in (warm-up)         20     22 0.000247
#>      Burn-in (SQN)         20     24 0.000186
#>          Averaging         80     80 0.000596
#> 
#>   Observed information positive definite: TRUE
#>   Largest coordinate one-Newton-step/standard error: 3.7e-06 (eta=~y5)
#>   Batch-means noise / naive SE: 4e-06 <= 0.75 (4 batches of 20)
#>   Largest optimisation noise / standard error: 0 (y1|t1)
#>   SQN curvature pairs: 4 accepted, 0 skipped (gain: sqn)
#>   Skipped steps in averaging: 0
#>   Halved steps in averaging: 0
#>   Backtracking halvings: 0
```
