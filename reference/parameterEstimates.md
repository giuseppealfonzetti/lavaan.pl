# Parameter estimates

If lavaan is attached after lavaan.pl, lavaan's version masks this one
and drops the pairwise standard errors; attach lavaan.pl last or call
`lavaan.pl::parameterEstimates()`.

## Usage

``` r
parameterEstimates(object, ...)

parameterestimates(object, ...)

lavParameterEstimates(object, ...)
```

## Arguments

- object:

  A fitted model of class `lavaan`.

- ...:

  Further arguments for
  [`lavaan::parameterEstimates()`](https://rdrr.io/pkg/lavaan/man/parameterEstimates.html).

## Value

The output of
[`lavaan::parameterEstimates()`](https://rdrr.io/pkg/lavaan/man/parameterEstimates.html),
with the standard errors of a `lavaan.pl` object.

## See also

[`lavaan::parameterEstimates()`](https://rdrr.io/pkg/lavaan/man/parameterEstimates.html)
