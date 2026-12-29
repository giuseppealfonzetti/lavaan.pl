# Update and Re-Fit a `lavaan.pl` Model

Re-fit a
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)
model with modified syntax or arguments, in the style of
[`stats::update()`](https://rdrr.io/r/stats/update.html).

## Usage

``` r
# S4 method for class 'lavaan.pl'
update(object, model, add, ..., evaluate = TRUE)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- model:

  Optional replacement model, in the same form accepted by
  [`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
  (lavaan syntax or a parameter table).

- add:

  Optional lavaan syntax appended to the original model. Requires the
  original model to be a character syntax string, and is ignored when
  `model` is supplied.

- ...:

  Further arguments overriding the original
  [`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
  call (e.g., `se`, `control`, `std.lv`, `data`).

- evaluate:

  Logical. If `TRUE` (default), the updated call is evaluated and the
  re-fitted
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)
  object is returned; if `FALSE`, the unevaluated call is returned for
  inspection.

## Value

A re-fitted
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)
object, or the updated call when `evaluate = FALSE`.

## Details

The method edits the recorded
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
call, replacing `model` (or extending it via `add`) and overriding any
argument supplied through `...`, then re-evaluates it in the caller's
environment.

Passing `arg = NULL` drops `arg` from the recorded call, as
[`stats::update()`](https://rdrr.io/r/stats/update.html) does. Passing
an argument under an alternate spelling recognized by lavaan (such as
`std_lv` for `std.lv`) replaces the recorded spelling cleanly instead of
creating duplicate options.

Because the refit re-evaluates the recorded call, the objects it
references (such as `data` or `model`) must still exist in the caller's
environment; otherwise supply them explicitly via
`update(fit, data = ...)`.

## See also

[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[`lavTestLRT()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavTestLRT.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
fit2 <- update(fit, add = "y1 ~~ y2")
anova(fit2, fit)
#> 
#> Mean and Variance Adjusted Chi-Squared Difference Test (method = “mean.var.adjusted.PLRT”, lavaan.pl)
#> 
#>      Df PL_AIC PL_BIC  Chisq Chisq diff Df diff Pr(>Chisq)
#> fit2  4  19940  20071 3.9667                              
#> fit   5  19938  20065 4.0462    0.09658       1      0.756
```
