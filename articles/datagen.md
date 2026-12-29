# Data generation

``` r

library(lavaan.pl)
```

Ordinal data for a factor model with many items can be simulated with
[`lavaan::simulateData()`](https://rdrr.io/pkg/lavaan/man/simulateData.html),
writing the population model with
[`paste()`](https://rdrr.io/r/base/paste.html).

``` r

# p = number of items, q = number of latent variables, n = number of observations
p <- 30; q <- 5; n <- 1000
items <- paste0("y", 1:p)
factors <- paste0("F", 1:q)
factor_of <- rep(seq_len(q), each = p / q)

# Random loadings and latent correlations, the same thresholds for every item
set.seed(123)
loadings <- runif(p, .4, .8)
R <- cov2cor(crossprod(matrix(rnorm(q * q), q)) + diag(q))
thr <- c(-1.5, 0, 1.5)

pairs <- which(upper.tri(R), arr.ind = TRUE)
population <- c(
  paste(factors, "=~", tapply(paste0(loadings, "*", items), factor_of, paste, collapse = " + ")),
  paste0(factors[pairs[, 1]], " ~~ ", R[pairs], "*", factors[pairs[, 2]]),
  paste0(factors, " ~~ 1*", factors),
  paste0(items, " | ", paste0(thr, "*t", seq_along(thr), collapse = " + "))
)
dat <- lavaan::simulateData(population, sample.nobs = n, seed = 123)
head(dat[, 1:6])
```

    ##   y1 y2 y3 y4 y5 y6
    ## 1  2  2  2  2  2  2
    ## 2  2  2  3  3  3  3
    ## 3  3  3  2  2  3  2
    ## 4  2  2  3  2  2  3
    ## 5  2  1  2  3  1  3
    ## 6  4  3  3  3  4  3

The model to fit has the same structure, with free parameters.

``` r

model <- paste(factors, "=~", tapply(items, factor_of, paste, collapse = " + "))
fit <- pmlcfa(model, dat, std.lv = TRUE)
pe <- parameterEstimates(fit)
head(data.frame(pe[pe$op == "=~", c("lhs", "op", "rhs", "est", "se")], true = loadings))
```

    ##   lhs op rhs       est         se      true
    ## 1  F1 =~  y1 0.5587152 0.03021962 0.5150310
    ## 2  F1 =~  y2 0.7537396 0.02354124 0.7153221
    ## 3  F1 =~  y3 0.5770924 0.02858818 0.5635908
    ## 4  F1 =~  y4 0.7399841 0.02415834 0.7532070
    ## 5  F1 =~  y5 0.7864725 0.02199395 0.7761869
    ## 6  F1 =~  y6 0.4015948 0.03679686 0.4182226
