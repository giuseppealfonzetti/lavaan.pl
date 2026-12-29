# Class for Representing a Fitted `lavaan.pl` Model

An S4 class extending
[lavaan::lavaan](https://rdrr.io/pkg/lavaan/man/lavaan-class.html) for
latent variable models fitted by pairwise likelihood with
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[`pmlcfa()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[`pmlsem()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
or
[`pmlgrowth()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md).

## Usage

``` r
# S4 method for class 'lavaan.pl'
coef(object, ...)

# S4 method for class 'lavaan.pl'
vcov(object, ...)

# S4 method for class 'lavaan.pl'
fitted(object, ...)

# S4 method for class 'lavaan.pl'
fitted.values(object, ...)

# S4 method for class 'lavaan.pl'
nobs(object, ...)

# S4 method for class 'lavaan.pl'
predict(object, ...)

# S4 method for class 'lavaan.pl'
show(object)
```

## Arguments

- object:

  An object of class `lavaan.pl`.

- ...:

  Further arguments passed to the corresponding lavaan method.

## Value

As the corresponding lavaan method.

## Slots

- `external`:

  A list containing `lavaanpl_internal`, the internal fit object
  (including cached variance matrices `vars` and pairwise likelihood
  ratio test results `plrt`).

## See also

[lavaan::lavaan](https://rdrr.io/pkg/lavaan/man/lavaan-class.html),
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[`summary()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/summary.md),
[`parameterEstimates()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/parameterEstimates.md),
[`fitMeasures()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/fitMeasures.md),
[`logLik()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/logLik.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
fit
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
coef(fit)
#> eta=~y1 eta=~y2 eta=~y3 eta=~y4 eta=~y5   y1|t1   y2|t1   y3|t1   y4|t1   y5|t1 
#>   0.389   0.397   0.472   0.376   0.340  -1.433  -0.550  -0.133  -0.716  -1.126 
vcov(fit)
#>         et=~y1 et=~y2 et=~y3 et=~y4 et=~y5  y1|t1  y2|t1  y3|t1  y4|t1  y5|t1
#> eta=~y1  0.013                                                               
#> eta=~y2  0.000  0.007                                                        
#> eta=~y3  0.001 -0.002  0.009                                                 
#> eta=~y4 -0.002 -0.002 -0.001  0.008                                          
#> eta=~y5 -0.003  0.001 -0.004  0.003  0.011                                   
#> y1|t1    0.000  0.000  0.000  0.000  0.000  0.003                            
#> y2|t1    0.000  0.000  0.000  0.000  0.000  0.000  0.002                     
#> y3|t1    0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.002              
#> y4|t1    0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.002       
#> y5|t1    0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.003
fitted(fit)
#> $cov
#>       y1    y2    y3    y4    y5
#> y1 1.000                        
#> y2 0.154 1.000                  
#> y3 0.183 0.187 1.000            
#> y4 0.146 0.149 0.177 1.000      
#> y5 0.132 0.135 0.160 0.128 1.000
#> 
#> $mean
#> y1 y2 y3 y4 y5 
#>  0  0  0  0  0 
#> 
#> $th
#>  y1|t1  y2|t1  y3|t1  y4|t1  y5|t1 
#> -1.433 -0.550 -0.133 -0.716 -1.126 
#> 
```
