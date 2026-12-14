# Print a glmnb_fast Fit

Prints the call, the coefficients, the degrees of freedom, the
deviances, the AIC and the estimate of theta of a fit of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md),
in the layout of [`print()`](https://rdrr.io/r/base/print.html) for a
fit of [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
# S3 method for class 'glmnb_fast'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- x:

  An object of class `"glmnb_fast"`.

- digits:

  Number of significant digits. Defaults to
  `max(3, getOption("digits") - 3)`.

- ...:

  Not used.

## Value

`x`, invisibly.

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
print(fit)
#> 
#> Call:  glmnb_fast(formula = Days ~ Sex + Age, data = MASS::quine)
#> 
#> Coefficients:
#> (Intercept)         SexM        AgeF1        AgeF2        AgeF3  
#>    2.693569     0.008441    -0.283632     0.348433     0.277383  
#> 
#> Degrees of Freedom: 145 Total (i.e. Null);  141 Residual
#> Null Deviance:       179 
#> Residual Deviance: 168.2     AIC: 1120 
#> Theta: 1.147  
```
