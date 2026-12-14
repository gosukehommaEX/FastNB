# Covariance Matrix of the Coefficients of a glmnb_fast Fit

Returns the covariance matrix of the estimated coefficients, the inverse
of the expected information with theta held at its estimate, which is
the matrix that [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns
for a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
# S3 method for class 'glmnb_fast'
vcov(object, complete = FALSE, ...)
```

## Arguments

- object:

  An object of class `"glmnb_fast"`.

- complete:

  Logical; if `TRUE`, coefficients dropped because of linear dependence
  get rows and columns of `NA`, as in
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) for `"glm"` objects. If
  `FALSE` (default), they are left out, as in
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) for a fit of
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

- ...:

  Not used.

## Value

A square numeric matrix with the names of the coefficients as row and
column names.

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
vcov(fit)
#>             (Intercept)         SexM        AgeF1        AgeF2        AgeF3
#> (Intercept)  0.04565886 -0.017286670 -0.040394827 -0.036581479 -0.038323152
#> SexM        -0.01728667  0.027449145  0.008928017  0.002872881  0.005638448
#> AgeF1       -0.04039483  0.008928017  0.058570901  0.035706646  0.036606165
#> AgeF2       -0.03658148  0.002872881  0.035706646  0.058050341  0.035362353
#> AgeF3       -0.03832315  0.005638448  0.036606165  0.035362353  0.063889247
```
