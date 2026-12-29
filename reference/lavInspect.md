# Inspect `lavaan.pl` Model Information

Extract internal matrices and quantities from a fitted `lavaan.pl` model
via
[`lavaan::lavInspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
[`lavaan::lavTech()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
or
[`lavaan::inspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html).
Information matrices (`"information"`, `"information.observed"`,
`"information.first.order"`, `"inverted.information"`, `"hessian"`), and
`"gradient"` are computed directly by the `lavaan.pl` engine. All other
quantities delegate to lavaan.

## Usage

``` r
# S3 method for class 'lavaan.pl'
lavInspect(object, what = "free", add_labels = TRUE, add_class = TRUE, ...)

# S3 method for class 'lavaan.pl'
lavTech(object, what = "free", add_labels = FALSE, add_class = FALSE, ...)

# S3 method for class 'lavaan.pl'
inspect(object, what = "free", ...)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- what:

  Character string specifying the quantity to extract.

- add_labels:

  Add parameter names, as in lavaan.

- add_class:

  Add lavaan's print class, as in lavaan.

- ...:

  Additional arguments passed to
  [`lavaan::lavInspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
  [`lavaan::lavTech()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
  or
  [`lavaan::inspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html).

## Value

The requested matrix, list, or vector.

## See also

[`lavaan::lavInspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
[`lavaan::lavTech()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
[`lavaan::inspect()`](https://rdrr.io/pkg/lavaan/man/lavInspect.html),
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
lavaan::lavInspect(fit, "est")
#> $lambda
#>      eta
#> y1 0.389
#> y2 0.397
#> y3 0.472
#> y4 0.376
#> y5 0.340
#> 
#> $theta
#>       y1    y2    y3    y4    y5
#> y1 0.849                        
#> y2 0.000 0.842                  
#> y3 0.000 0.000 0.778            
#> y4 0.000 0.000 0.000 0.859      
#> y5 0.000 0.000 0.000 0.000 0.885
#> 
#> $psi
#>     eta
#> eta   1
#> 
#> $nu
#>    intrcp
#> y1      0
#> y2      0
#> y3      0
#> y4      0
#> y5      0
#> 
#> $alpha
#>     intrcp
#> eta      0
#> 
#> $tau
#>       thrshl
#> y1|t1 -1.433
#> y2|t1 -0.550
#> y3|t1 -0.133
#> y4|t1 -0.716
#> y5|t1 -1.126
#> 
#> $delta
#>    scales
#> y1      1
#> y2      1
#> y3      1
#> y4      1
#> y5      1
#> 
lavaan::lavInspect(fit, "information.observed")
#>         et=~y1 et=~y2 et=~y3 et=~y4 et=~y5  y1|t1  y2|t1  y3|t1  y4|t1  y5|t1
#> eta=~y1  0.109                                                               
#> eta=~y2  0.025  0.184                                                        
#> eta=~y3  0.026  0.071  0.169                                                 
#> eta=~y4  0.031  0.059  0.059  0.179                                          
#> eta=~y5  0.025  0.023  0.057  0.012  0.148                                   
#> y1|t1   -0.012 -0.003 -0.003 -0.003 -0.003  1.171                            
#> y2|t1   -0.001 -0.009 -0.004 -0.003 -0.001 -0.027  2.296                     
#> y3|t1    0.000  0.000  0.000  0.000  0.001 -0.034 -0.069  2.553              
#> y4|t1   -0.001 -0.004 -0.004 -0.011 -0.001 -0.024 -0.046 -0.060  2.123       
#> y5|t1   -0.002 -0.002 -0.005 -0.001 -0.012 -0.017 -0.032 -0.041 -0.028  1.591
```
