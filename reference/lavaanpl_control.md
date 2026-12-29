# Control options of the estimation

Configure optimization controls for `"QN"`, `"SA-QN"`, or `"SA"`.

## Usage

``` r
lavaanpl_control(method = c("QN", "SA-QN", "SA"), ...)
```

## Arguments

- method:

  Estimation method: `"QN"`, `"SA-QN"`, or `"SA"`.

- ...:

  Method-specific control options. For `"QN"`: `grtol`, `xtol`,
  `stepmax`, `maxeval`. For `"SA"`: `pairs_per_iteration`, `alpha`,
  `burn_iterations`, `average_iterations`, `tol`, `sqn_memory`, `decay`,
  `seed`. For `"SA-QN"`: `pairs_per_iteration`, `alpha`,
  `burn_iterations`, `sqn_memory`, `fisher_damping`, `full_fisher`
  (`FALSE` starts QN from the burn-in gain instead of the full Fisher
  inverse), `seed`, `nstarts`, plus the `"QN"` options.

## Value

A control object to be passed to
[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md)
via `control`.

## Details

- `"QN"` (default) runs
  [`ucminf::ucminf()`](https://rdrr.io/pkg/ucminf/man/ucminf.html)
  directly from starting values.

- `"SA-QN"` (experimental) runs the burn-in phases of `"SA"` (warm-up
  and SQN), then refines to exact optimality with
  [`ucminf::ucminf()`](https://rdrr.io/pkg/ucminf/man/ucminf.html).

- `"SA"` (experimental) runs warm-up and SQN burn-in, then frozen-gain
  Polyak-Ruppert averaging with batch-means stopping.

## See also

[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[`lavaanpl_diagnostics()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_diagnostics.md),
[`ucminf::ucminf()`](https://rdrr.io/pkg/ucminf/man/ucminf.html)

## Examples

``` r
fit <- pmlcfa(
  "eta =~ y1 + y2 + y3 + y4 + y5",
  LSAT,
  std.lv = TRUE,
  control = lavaanpl_control("QN", maxeval = 200)
)
```
