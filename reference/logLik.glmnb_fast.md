# Log-Likelihood of a glmnb_fast Fit

Returns the maximized log-likelihood. The number of parameters counts
theta unless it was held fixed, as in
[`logLik()`](https://rdrr.io/r/stats/logLik.html) for a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), so that
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) agree with those of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
# S3 method for class 'glmnb_fast'
logLik(object, ...)
```

## Arguments

- object:

  An object of class `"glmnb_fast"`.

- ...:

  Not used.

## Value

An object of class `"logLik"` with attributes `df` (the rank of the
model matrix plus 1 when theta is estimated) and `nobs` (the number of
observations, including those with weight 0, as in
[`logLik()`](https://rdrr.io/r/stats/logLik.html) for a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)).

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
logLik(fit)
#> 'log Lik.' -553.9066 (df=6)
AIC(fit)
#> [1] 1119.813
```
