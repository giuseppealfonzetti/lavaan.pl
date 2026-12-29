# Fit CFA, SEM and Growth Models by Pairwise Likelihood

Fit Confirmatory Factor Analysis (CFA), Structural Equation Models
(SEM), and Latent Growth Curve models by pairwise likelihood using the
`lavaan.pl` engine inside the
[`lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html) framework.

## Usage

``` r
lavaan.pl(
  model,
  data = NULL,
  model.type = c("sem", "cfa", "growth"),
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
)

pmlcfa(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
)

pmlsem(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
)

pmlgrowth(
  model,
  data = NULL,
  std.lv = FALSE,
  ordered = TRUE,
  estimator = "PML",
  estimator.args = list(ncores = 1, computevar_numderiv = FALSE),
  start = NULL,
  control = lavaanpl_control(),
  verbose = FALSE,
  silent = FALSE,
  ...
)
```

## Arguments

- model:

  A description of the user-specified model using lavaan syntax or a
  parameter table.

- data:

  A data frame or matrix containing the observed variables.

- model.type:

  The lavaan function whose defaults are used: `"sem"`, `"cfa"`, or
  `"growth"`.

- std.lv:

  If `TRUE`, fix latent (residual) variances to 1.0; otherwise fix the
  first loading to 1.0.

- ordered:

  `TRUE` to treat all items as ordinal, `FALSE` for the lavaan default,
  or a character vector of ordinal item names.

- estimator:

  Must be `"PML"`.

- estimator.args:

  A list with `ncores` and `computevar_numderiv`.

- start:

  A vector of starting values in lavaan's free-parameter order, a
  parameter table, or a fitted `lavaan` or `lavaan.pl` object.

- control:

  Control object from
  [`lavaanpl_control()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_control.md),
  which also selects the method.

- verbose:

  If `TRUE`, print progress.

- silent:

  If `TRUE`, suppress warnings and messages raised during the fit
  (errors are still raised). Cannot be `TRUE` together with
  `verbose = TRUE`. Whether or not `silent` is `TRUE`, all warnings
  raised during the fit are recorded in
  `get_lavaanpl_internal(fit, "warnings")`.

- ...:

  Additional arguments passed to
  [`lavaan::lavaan()`](https://rdrr.io/pkg/lavaan/man/lavaan.html), such
  as `test = "none"` or `samplestats = FALSE`.

## Value

An object of class
[`lavaan.pl`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

## Details

Not all [`lavaan`](https://rdrr.io/pkg/lavaan/man/lavaan.html) options
can be used at present. Key options:

- `information`:

  Only `"observed"` is currently supported.

- `se`:

  `"robust.huber.white"` (default; alias `"sandwich"`),
  `"robust.cluster"` (default when `cluster` is specified),
  `"standard"`, `"first.order"`, `"bootstrap"`, or `"none"`.

- `conditional.x`:

  `TRUE` whenever the model has covariates, also for numeric items.

## References

Katsikatsou, M., Moustaki, I., Yang-Wallentin, F., & Jöreskog, K. G.
(2012). Pairwise likelihood estimation for factor analysis models with
ordinal data. *Computational Statistics & Data Analysis*, 56(12),
4243–4258.
[doi:10.1016/j.csda.2012.04.010](https://doi.org/10.1016/j.csda.2012.04.010)

Alfonzetti, G., Bellio, R., Chen, Y., & Moustaki, I. (2025). Pairwise
stochastic approximation for confirmatory factor analysis of categorical
data. *British Journal of Mathematical and Statistical Psychology*,
78(1), 22–43.
[doi:10.1111/bmsp.12347](https://doi.org/10.1111/bmsp.12347)

## See also

[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
[`lavaanpl_control()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_control.md),
[`lavaanpl_diagnostics()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_diagnostics.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
summary(fit)
#> lavaan.pl 0.1.0.9002 ended normally after 25 iterations
#> 
#>   Estimator                                        PML
#>   Optimization method                               QN
#>   Number of model parameters                        10
#> 
#>   Number of observations                          1000
#> 
#> Model Test User Model:
#>                                               Standard      Scaled
#>   Test Statistic                                 4.046       8.705
#>   Degrees of freedom                                 5       8.706
#>   P-value (Unknown)                                 NA       0.436
#>   Scaling correction factor                                  0.465
#>     mean+var adjusted correction (PML)                            
#> 
#> Parameter Estimates:
#> 
#>   Parameterization                               Delta
#>   Standard errors                             Sandwich
#>   Information bread                           Observed
#>   Observed information based on                Hessian
#> 
#> Latent Variables:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>   eta =~                                              
#>     y1                0.389    0.113    3.432    0.001
#>     y2                0.397    0.086    4.622    0.000
#>     y3                0.472    0.094    5.028    0.000
#>     y4                0.376    0.089    4.242    0.000
#>     y5                0.340    0.103    3.305    0.001
#> 
#> Thresholds:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>     y1|t1            -1.433    0.059  -24.445    0.000
#>     y2|t1            -0.550    0.042  -13.139    0.000
#>     y3|t1            -0.133    0.040   -3.351    0.001
#>     y4|t1            -0.716    0.044  -16.438    0.000
#>     y5|t1            -1.126    0.050  -22.405    0.000
#> 
#> Variances:
#>                    Estimate  Std.Err  z-value  P(>|z|)
#>    .y1                0.849                           
#>    .y2                0.842                           
#>    .y3                0.778                           
#>    .y4                0.859                           
#>    .y5                0.885                           
#>     eta               1.000                           
#> 
```
