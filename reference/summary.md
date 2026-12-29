# Summary for `lavaan.pl` Models

Print and return a summary of a fitted `lavaan.pl` model, delegating to
lavaan's [`base::summary()`](https://rdrr.io/r/base/summary.html) method
(see [lavaan::lavaan](https://rdrr.io/pkg/lavaan/man/lavaan-class.html))
with the sandwich standard errors and pairwise likelihood test
statistics computed by `lavaan.pl`.

## Usage

``` r
# S4 method for class 'lavaan.pl'
summary(object, ...)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- ...:

  Additional arguments passed to lavaan's `summary()` method, such as
  `standardized = TRUE`, `fit.measures = TRUE`, or `rsquare = TRUE`.

## Value

An object of class `c("lavaan.pl.summary", "lavaan.summary")` as
returned by lavaan's `summary()` method.

## See also

[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
[`parameterEstimates()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/parameterEstimates.md),
[`standardizedSolution()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/standardizedSolution.md),
[`fitMeasures()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/fitMeasures.md)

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
summary(fit, standardized = TRUE)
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
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>   eta =~                                                                
#>     y1                0.389    0.113    3.432    0.001    0.389    0.389
#>     y2                0.397    0.086    4.622    0.000    0.397    0.397
#>     y3                0.472    0.094    5.028    0.000    0.472    0.472
#>     y4                0.376    0.089    4.242    0.000    0.376    0.376
#>     y5                0.340    0.103    3.305    0.001    0.340    0.340
#> 
#> Thresholds:
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>     y1|t1            -1.433    0.059  -24.445    0.000   -1.433   -1.433
#>     y2|t1            -0.550    0.042  -13.139    0.000   -0.550   -0.550
#>     y3|t1            -0.133    0.040   -3.351    0.001   -0.133   -0.133
#>     y4|t1            -0.716    0.044  -16.438    0.000   -0.716   -0.716
#>     y5|t1            -1.126    0.050  -22.405    0.000   -1.126   -1.126
#> 
#> Variances:
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>    .y1                0.849                               0.849    0.849
#>    .y2                0.842                               0.842    0.842
#>    .y3                0.778                               0.778    0.778
#>    .y4                0.859                               0.859    0.859
#>    .y5                0.885                               0.885    0.885
#>     eta               1.000                               1.000    1.000
#> 
```
