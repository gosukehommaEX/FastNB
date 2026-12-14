# FastNB

**Fast Negative Binomial Regression**

## Overview

`FastNB` is an R package for fitting negative binomial regression models
(log link, variance `mu + mu^2 / theta`) by maximum likelihood much
faster than
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), with the
same estimates, standard errors and fitted objects. This package
implements:

- **A joint Newton iteration in C++** for the regression coefficients
  and the logarithm of theta, in place of the alternation between
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) and `theta.ml()`
  written in R.
- **Dispersion sums from the frequencies of the counts**: the sums of
  the digamma and trigamma functions needed for theta are computed
  without special functions for integer counts.
- **A formula interface** whose fitted objects work with
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html) and the other methods for
  generalized linear models.
- **A matrix interface and a batch routine** for simulation studies,
  which estimate the rate ratio of two groups, optionally adjusted for
  covariates such as baseline counts and stratification factors, in
  thousands of simulated trials in one call.

## Installation

``` r

# install.packages("devtools")
devtools::install_github("gosukehommaEX/FastNB", build_vignettes = TRUE)
```

## Main Functions

| Function | Description |
|----|----|
| [`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md) | Negative binomial regression with the arguments and the fitted object of [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) |
| [`glmnb_fit_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md) | The same fit from a design matrix, for repeated fits inside simulation loops |
| [`nbcontrast_fast()`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md) | Log rate ratio of two groups (adjusted for covariates if given), its standard error and the Wald statistic in every row of a matrix of counts |

The fitted objects of
[`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
have [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) (Wald) and
[`anova()`](https://rdrr.io/r/stats/anova.html) (likelihood ratio tests
with theta re-estimated in every model) methods, and the methods for
`"glm"` objects apply to them.

## Examples

``` r

library(FastNB)

# Formula interface: the same fit as MASS::glm.nb()
fit <- glmnb_fast(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
summary(fit)

# Likelihood ratio tests of the terms, theta re-estimated in every model
anova(glmnb_fast(Days ~ Sex + Age + Eth, data = MASS::quine))

# Many simulated two-group trials at once (one row per trial)
set.seed(1)
nsim <- 1000
group <- rep(c("C", "T"), each = 50)
count <- matrix(rnbinom(nsim * 100, size = 0.8,
                        mu = rep(ifelse(group == "C", 1.2, 0.8), each = nsim)),
                nsim, 100)
res <- nbcontrast_fast(count, exposure = 1, group = group, control = "C")
mean(abs(res$statistic) > qnorm(0.975), na.rm = TRUE)
```

## Validation

The tests compare the estimates with values computed independently in
Python (scipy) and with
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html). The
scripts in `inst/reproduce/` reproduce published negative binomial
analyses (Lawless 1987; Cameron and Trivedi 1986; Deb and Trivedi 1997),
and those in `inst/validation/` compare the fits with
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) over
simulated data sets and measure the computing times.

## References

Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on
count data: comparisons and applications of some estimators and tests.
*Journal of Applied Econometrics*, 1, 29-53.

Deb, P. and Trivedi, P. K. (1997). Demand for medical care by the
elderly: a finite mixture approach. *Journal of Applied Econometrics*,
12, 313-336.

Lawless, J. F. (1987). Negative binomial and mixed Poisson regression.
*The Canadian Journal of Statistics*, 15, 209-225.

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th edition. Springer, New York. ISBN 0-387-95457-0.

## License

GPL (\>= 2)
