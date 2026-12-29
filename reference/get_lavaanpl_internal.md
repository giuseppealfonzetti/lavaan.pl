# Extract the Internal `lavaan.pl` Fit Object

Returns the `lavaanpl_internal` list stored inside a fitted
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md)
object, optionally extracting a single named element.

## Usage

``` r
get_lavaanpl_internal(object, what)
```

## Arguments

- object:

  An object of class
  [lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md).

- what:

  Optional character scalar naming an element to extract from the
  internal list. If omitted, the entire list is returned.

## Value

The full `lavaanpl_internal` list, or the requested element when `what`
is supplied.

## See also

[`lavaan.pl()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl.md),
[lavaan.pl](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaan.pl-class.md),
[`lavaanpl_diagnostics()`](https://giuseppealfonzetti.github.io/lavaan.pl/reference/lavaanpl_diagnostics.md)

## Examples

``` r
fit <- pmlcfa("eta =~ y1 + y2 + y3 + y4 + y5", LSAT, std.lv = TRUE)
names(get_lavaanpl_internal(fit))
#>  [1] "data"             "model"            "control"          "dims"            
#>  [5] "method"           "lincon"           "blocks"           "cpp_inputs"      
#>  [9] "lavaan_map"       "version"          "cores"            "dx_tol"          
#> [13] "init"             "num_fit"          "parameter_vector" "cache"           
#> [17] "rtime"            "vars"             "plrt"             "warnings"        
get_lavaanpl_internal(fit, "method")
#> [1] "QN"
```
