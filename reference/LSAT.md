# The Law School Admission Test (LSAT), Section VI

The LSAT is a classical example in educational testing for measuring
ability traits. This test was designed to measure a single latent
ability scale.

## Usage

``` r
LSAT
```

## Format

A data frame with 1000 rows and 5 binary columns (`y1` to `y5`).

## Source

Part of the data set given in Bock and Lieberman (1970).

## References

Bartholomew, D., Steel, F., Moustaki, I., & Galbraith, J. (2002). *The
Analysis and Interpretation of Multivariate Data for Social Scientists*.
London: Chapman and Hall.

Bock, R., & Lieberman, M. (1970). Fitting a response model for \\n\\
dichotomously scored items. *Psychometrika*, 35, 179–197.

## Examples

``` r
str(LSAT)
#> 'data.frame':    1000 obs. of  5 variables:
#>  $ y1: Ord.factor w/ 2 levels "0"<"1": 1 1 1 1 1 1 1 1 1 1 ...
#>  $ y2: Ord.factor w/ 2 levels "0"<"1": 1 1 1 1 1 1 1 1 1 1 ...
#>  $ y3: Ord.factor w/ 2 levels "0"<"1": 1 1 1 1 1 1 1 1 1 1 ...
#>  $ y4: Ord.factor w/ 2 levels "0"<"1": 1 1 1 1 1 1 1 1 1 2 ...
#>  $ y5: Ord.factor w/ 2 levels "0"<"1": 1 1 1 2 2 2 2 2 2 1 ...
```
