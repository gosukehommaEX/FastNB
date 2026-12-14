# Wald Confidence Intervals for the Coefficients of a glmnb_fast Fit

Computes Wald confidence intervals, `coef -/+ z * se`, where `z` is the
standard normal quantile for `level` and `se` the standard error from
[`vcov.glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/vcov.glmnb_fast.md).
These are the intervals of
[`confint.default()`](https://rdrr.io/r/stats/confint.html).
([`confint()`](https://rdrr.io/r/stats/confint.html) for a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) gives
profile likelihood intervals instead.)

## Usage

``` r
# S3 method for class 'glmnb_fast'
confint(object, parm, level = 0.95, ...)
```

## Arguments

- object:

  An object of class `"glmnb_fast"`.

- parm:

  Optional names or indices of the coefficients. All coefficients by
  default.

- level:

  The confidence level, a single number in (0, 1). Defaults to 0.95.

- ...:

  Not used.

## Value

A matrix with one row per coefficient and columns for the lower and
upper limits, labelled in percent (for example `"2.5 %"` and
`"97.5 %"`).

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
confint(fit)
#>                  2.5 %    97.5 %
#> (Intercept)  2.2747656 3.1123733
#> SexM        -0.3162817 0.3331635
#> AgeF1       -0.7579713 0.1907072
#> AgeF2       -0.1237941 0.8206592
#> AgeF3       -0.2180236 0.7727901
exp(confint(fit, "SexM"))
#>          2.5 %   97.5 %
#> SexM 0.7288541 1.395375
```
