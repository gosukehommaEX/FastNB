# FastNB 0.1.0

* Initial version.
* `glmnb_fast()` fits negative binomial regression models with the
  arguments, estimates, standard errors and fitted object of
  `MASS::glm.nb()`, by a joint Newton iteration in C++ for the coefficients
  and the logarithm of theta. Methods `print()`, `summary()`, `vcov()`,
  `logLik()`, `confint()` (Wald intervals) and `anova()` (likelihood ratio
  tests of the terms of one fit or of nested fits, with theta re-estimated
  in every model).
* `glmnb_fit_fast()` fits the same model from a design matrix.
* `nbcontrast_fast()` estimates the rate ratio of two groups in every row of
  a matrix of counts, optionally adjusted for covariates (numeric vectors,
  factors, or matrices that vary between rows).
* Scripts in `inst/reproduce/` reproduce published analyses: Lawless (1987),
  Cameron and Trivedi (1986) and Deb and Trivedi (1997).
