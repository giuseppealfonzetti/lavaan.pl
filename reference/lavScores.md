# Casewise pairwise log-likelihood scores

Computes casewise scores (gradients per observation) using the
`lavaan.pl` C++ engine when `object` is a `lavaan.pl` fit, or delegates
to
[`lavaan::lavScores()`](https://rdrr.io/pkg/lavaan/man/lav_scores.html)
otherwise.

## Usage

``` r
lavScores(object, ...)
```

## Arguments

- object:

  A fitted model of class `lavaan.pl` or `lavaan`.

- ...:

  Additional arguments. For `lavaan.pl` fits, accepts `lavaan`'s
  `scaling` (only `FALSE`), `ignore_constraints`, `remove_duplicated`,
  and `remove_empty_cases`, in snake or dotted case. With equality
  constraints, full scores (`remove_duplicated = FALSE`) need
  `ignore_constraints = TRUE`. Non-`lavaan.pl` objects are forwarded
  untouched to
  [`lavaan::lavScores()`](https://rdrr.io/pkg/lavaan/man/lav_scores.html).

## Value

A matrix of casewise scores in `lavaan`'s free-parameter order, with
rows in the original case order across groups.

## See also

[`lavaan::lavScores()`](https://rdrr.io/pkg/lavaan/man/lav_scores.html),
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
