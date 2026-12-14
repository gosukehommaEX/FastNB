# FastNB 0.1.0

* Initial version.
* `glmnb_fast()` fits negative binomial regression models with the
  arguments, estimates, standard errors and fitted object of
  `MASS::glm.nb()`, by a joint Newton iteration in C++ for the coefficients
  and the logarithm of theta. Methods `print()`, `summary()`, `vcov()`,
  `logLik()` and `confint()` (Wald intervals).
* `glmnb_fit_fast()` fits the same model from a design matrix.
* `nbcontrast_fast()` estimates the rate ratio of two groups in every row of
  a matrix of counts.
