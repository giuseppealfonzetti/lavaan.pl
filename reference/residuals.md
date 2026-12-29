# Model Residuals for `lavaan.pl` Models

Extract residuals from a fitted `lavaan.pl` model by delegating to
lavaan's [`stats::residuals()`](https://rdrr.io/r/stats/residuals.html)
method (see
[lavaan::lavaan](https://rdrr.io/pkg/lavaan/man/lavaan-class.html)).
Requires sample statistics (i.e., the model must not have been fitted
with `samplestats = FALSE`).

## Usage

``` r
# S4 method for class 'lavaan.pl'
residuals(object, ...)

# S4 method for class 'lavaan.pl'
resid(object, ...)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- ...:

  Additional arguments passed to lavaan's `residuals()` method, such as
  `type = "cor"`.

## Value

As lavaan's `residuals()` method.

## See also

[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
[`fitMeasures()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/fitMeasures.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
residuals(fit, type = "cor")
#> $type
#> [1] "cor.bollen"
#> 
#> $cov
#>        y1     y2     y3     y4     y5
#> y1  0.000                            
#> y2  0.016  0.000                     
#> y3  0.044  0.002  0.000              
#> y4 -0.039 -0.038  0.009  0.000       
#> y5 -0.066  0.037 -0.055  0.073  0.000
#> 
#> $mean
#> y1 y2 y3 y4 y5 
#>  0  0  0  0  0 
#> 
#> $th
#> y1|t1 y2|t1 y3|t1 y4|t1 y5|t1 
#>     0     0     0     0     0 
#> 
```
