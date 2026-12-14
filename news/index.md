# Changelog

## FastNB 0.1.0

- Initial version.
- [`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
  fits negative binomial regression models with the arguments,
  estimates, standard errors and fitted object of
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), by a
  joint Newton iteration in C++ for the coefficients and the logarithm
  of theta. Methods [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) (Wald intervals)
  and [`anova()`](https://rdrr.io/r/stats/anova.html) (likelihood ratio
  tests of the terms of one fit or of nested fits, with theta
  re-estimated in every model).
- [`glmnb_fit_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)
  fits the same model from a design matrix.
- [`nbcontrast_fast()`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md)
  estimates the rate ratio of two groups in every row of a matrix of
  counts, optionally adjusted for covariates (numeric vectors, factors,
  or matrices that vary between rows).
- Scripts in `inst/reproduce/` reproduce published analyses: Lawless
  (1987), Cameron and Trivedi (1986) and Deb and Trivedi (1997).
