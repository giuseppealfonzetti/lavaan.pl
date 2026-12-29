# Likelihood ratio test for nested models

Likelihood ratio test for nested models

## Usage

``` r
lavTestLRT(object, ...)

# S4 method for class 'lavaan.pl'
anova(object, ...)
```

## Arguments

- object:

  Object of class `lavaan`.

- ...:

  Further objects of class `lavaan`, and arguments for
  [`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html)
  (including `model_names` / `model.names`).

## Value

An object of class `anova`, as
[`lavaan::lavTestLRT()`](https://rdrr.io/pkg/lavaan/man/lavTestLRT.html).
When all models are of class `lavaan.pl`, the difference tests are
adjusted pairwise likelihood ratio tests.
