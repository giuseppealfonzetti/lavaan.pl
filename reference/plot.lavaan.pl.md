# Plots of the optimisation

Traces of the optimisation across passes over the pairs (SA) or
iterations (QN), with a background band for each phase.

## Usage

``` r
# S3 method for class 'lavaan.pl'
plot(x, type = c("trace", "objective", "noise"), blocks = NULL, ...)
```

## Arguments

- x:

  A `lavaan.pl` object from
  [`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md).

- type:

  `"trace"`, `"objective"`, or `"noise"` (`method = "SA"` only).

- blocks:

  lavaan model matrices to show, such as `"lambda"` or `"psi"`. If
  `NULL`, all of them.

- ...:

  Unused.

## Value

The plotted data, invisibly. Without the `tinyplot` package, a warning
and the data.

## See also

[`lavaanpl_diagnostics()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_diagnostics.md)
