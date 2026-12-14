# Likelihood Ratio Tests for Negative Binomial Fits

Likelihood ratio tests for fits of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md):
of the terms of one model added sequentially, or of a sequence of nested
models. Theta is re-estimated in every model unless it was held fixed.

## Usage

``` r
# S3 method for class 'glmnb_fast'
anova(object, ..., test = "Chisq")
```

## Arguments

- object:

  A fit of
  [`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md).

- ...:

  Further fits of
  [`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
  to be compared with `object`.

- test:

  The test: `"Chisq"` (default; `"LRT"` is accepted as a synonym), the
  likelihood ratio test referred to the chi-squared distribution, the
  only test implemented.

## Value

An object of class `c("anova", "data.frame")` with a heading. For one
fit, one row per model of the sequence (the first labelled `"NULL"`, the
others by the term added) and the columns `theta`, `Df` (degrees of
freedom of the term), `LR stat.`, `Resid. Df`, `2 x log-lik.` and
`Pr(>Chi)`. For several fits, one row per model in the order of the
comparisons and the columns `theta`, `Resid. Df`, `2 x log-lik.`, `Df`,
`LR stat.` and `Pr(>Chi)`; the heading gives the formulas.

## Details

With one fit, the terms of its formula are added one at a time, from the
first to the last, and each model of the sequence is refitted by
[`glmnb_fit_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)
with the same response, prior weights, offset and control, so that every
row tests one term with theta re-estimated under both models.
([`anova()`](https://rdrr.io/r/stats/anova.html) for a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) holds theta
at its estimate in the largest model instead, and says so in a warning.)
When theta was fixed in the fit (the argument `theta` of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)),
it is held at the same value in every model, and the table gives the
statistics and P values of
`anova(glm(..., family = MASS::negative.binomial(theta)), test = "Chisq", dispersion = 1)`.
The first row is the model with the intercept only, or the model with no
coefficient (the mean equal to the exponential of the offset) when the
formula has no intercept. Coefficients that are not estimable in the
full model (`NA`) are left out of every model, so a term with none left
adds 0 degrees of freedom and has no test.

With several fits, the models are sorted by their residual degrees of
freedom, from the largest, and each is compared with the one before it.
The values (theta, residual degrees of freedom, twice the
log-likelihood, the statistics and the P values) are those of
[`anova()`](https://rdrr.io/r/stats/anova.html) for the same fits of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html); the table
is printed in the layout of the tables of
[`anova`](https://rdrr.io/r/stats/anova.html). The fits must have the
same response and the same number of observations, and should be nested;
this is not checked.

## See also

[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md),
[`logLik.glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/logLik.glmnb_fast.md)

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex + Age + Eth, data = MASS::quine)
anova(fit)
#> Likelihood ratio tests of negative binomial models
#> 
#> Response: Days
#> 
#> Terms added sequentially (first to last); theta re-estimated in each model
#> 
#>       theta Df LR stat. Resid. Df 2 x log-lik.  Pr(>Chi)    
#> NULL 1.0668                   145      -1118.3              
#> Sex  1.0741  1   0.9927       144      -1117.3 0.3190950    
#> Age  1.1474  3   9.4611       141      -1107.8 0.0237486 *  
#> Eth  1.2507  1  12.1605       140      -1095.7 0.0004881 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
fit0 <- glmnb_fast(Days ~ Sex, data = MASS::quine)
anova(fit0, fit)
#> Likelihood ratio tests of negative binomial models
#> 
#> Model 1: Days ~ Sex
#> Model 2: Days ~ Sex + Age + Eth
#>    theta Resid. Df 2 x log-lik. Df LR stat.  Pr(>Chi)    
#> 1 1.0741       144      -1117.3                          
#> 2 1.2507       140      -1095.7  4   21.622 0.0002383 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
