# Standardized Solution

Extract the standardized solution from a fitted `lavaan.pl` model,
delegating to
[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html)
with the standard errors computed by `lavaan.pl`. If lavaan is attached
after lavaan.pl, lavaan's version masks this one and drops the pairwise
standard errors; attach lavaan.pl last or call
`lavaan.pl::standardizedSolution()`.

## Usage

``` r
standardizedSolution(object, ...)

standardizedsolution(object, ...)

standardisedSolution(object, ...)

standardisedsolution(object, ...)
```

## Arguments

- object:

  A fitted model of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)
  or `lavaan`.

- ...:

  Further arguments passed to
  [`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html).

## Value

The output of
[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html),
with the standard errors of a `lavaan.pl` object.

## See also

[`lavaan::standardizedSolution()`](https://rdrr.io/pkg/lavaan/man/standardizedSolution.html),
[`parameterEstimates()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/parameterEstimates.md),
[`summary()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/summary.md)
