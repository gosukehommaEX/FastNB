# Print the Summary of a glmnb_fast Fit

Prints the summary of a fit of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
in the layout of [`summary()`](https://rdrr.io/r/base/summary.html) for
a fit of [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
# S3 method for class 'summary.glmnb_fast'
print(
  x,
  digits = max(3L, getOption("digits") - 3L),
  signif.stars = getOption("show.signif.stars"),
  ...
)
```

## Arguments

- x:

  An object of class `"summary.glmnb_fast"`.

- digits:

  Number of significant digits. Defaults to
  `max(3, getOption("digits") - 3)`.

- signif.stars:

  Logical; whether significance stars are printed. Defaults to
  `getOption("show.signif.stars")`.

- ...:

  Further arguments passed to
  [`printCoefmat`](https://rdrr.io/r/stats/printCoefmat.html).

## Value

`x`, invisibly.

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
print(summary(fit), digits = 4)
#> 
#> Call:
#> glmnb_fast(formula = Days ~ Sex + Age, data = MASS::quine)
#> 
#> Coefficients:
#>              Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  2.693569   0.213679  12.606   <2e-16 ***
#> SexM         0.008441   0.165678   0.051    0.959    
#> AgeF1       -0.283632   0.242014  -1.172    0.241    
#> AgeF2        0.348433   0.240936   1.446    0.148    
#> AgeF3        0.277383   0.252763   1.097    0.272    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> (Dispersion parameter for Negative Binomial(1.1474) family taken to be 1)
#> 
#>     Null deviance: 179.04  on 145  degrees of freedom
#> Residual deviance: 168.22  on 141  degrees of freedom
#> AIC: 1119.8
#> 
#> Number of Newton iterations: 4
#> 
#>               Theta: 1.1474
#>           Std. Err.: 0.1413
#> 
#>  2 x log-likelihood: -1107.813
```
