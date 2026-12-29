# Nonparametric bootstrap for `lavaan.pl` models

Runs nonparametric bootstrap replications using the `lavaan.pl` engine
when `object` is a `lavaan.pl` fit, or delegates to
[`lavaan::bootstrapLavaan()`](https://rdrr.io/pkg/lavaan/man/bootstrap.html)
otherwise. Parallel execution is supported via `mizu` (shared-memory
worker pool).

## Usage

``` r
bootstrapLavaan(object, ...)
```

## Arguments

- object:

  A fitted model of class `lavaan.pl` or `lavaan`.

- ...:

  Arguments for bootstrapping. For `lavaan.pl` fits, accepts both lavaan
  0.7 snake_case (`r`, `fun`, `keep_idx`) and dotted (`R`, `FUN`,
  `keep.idx`) spellings alongside `type` (`"ordinary"`), `parallel`
  (`"no"` or `"mizu"`), `ncpus`, `pool`, `iseed`, `verbose`, and extra
  arguments forwarded to `FUN`. Non-`lavaan.pl` objects are forwarded
  untouched to
  [`lavaan::bootstrapLavaan()`](https://rdrr.io/pkg/lavaan/man/bootstrap.html).

## Value

A matrix with one row per successful bootstrap replication, with
attribute `"error.idx"` listing any failed draws (and `"boot.idx"` if
`keep_idx = TRUE`).

## See also

[`lavaan::bootstrapLavaan()`](https://rdrr.io/pkg/lavaan/man/bootstrap.html),
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
