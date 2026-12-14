# Summary of a glmnb_fast Fit

Summarizes a fit of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
in the form of [`summary()`](https://rdrr.io/r/base/summary.html) for a
fit of [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html):
Wald z tests of the coefficients with the dispersion taken to be 1, the
deviances, the AIC, the estimate of theta with its standard error, and
twice the maximized log-likelihood.

## Usage

``` r
# S3 method for class 'glmnb_fast'
summary(object, ...)
```

## Arguments

- object:

  An object of class `"glmnb_fast"`.

- ...:

  Not used.

## Value

An object of class `"summary.glmnb_fast"`, a list with elements `call`,
`coefficients` (a matrix with columns `Estimate`, `Std. Error`,
`z value` and `Pr(>|z|)`, without the coefficients dropped because of
linear dependence), `aliased`, `dispersion` (1), `df`, `deviance`,
`null.deviance`, `df.residual`, `df.null`, `aic`, `iter`, `theta`,
`SE.theta`, `twologlik`, `fixed.theta`, `converged` and `cov.unscaled`.

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
summary(fit)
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
summary(fit)$coefficients
#>                 Estimate Std. Error     z value     Pr(>|z|)
#> (Intercept)  2.693569434  0.2136793 12.60566116 1.965177e-36
#> SexM         0.008440896  0.1656778  0.05094765 9.593672e-01
#> AgeF1       -0.283632041  0.2420143 -1.17196418 2.412114e-01
#> AgeF2        0.348432576  0.2409364  1.44616007 1.481323e-01
#> AgeF3        0.277383242  0.2527632  1.09740349 2.724651e-01
```
