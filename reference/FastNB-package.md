# FastNB: Fast Negative Binomial Regression

Fits the negative binomial regression model with a log link and the
variance `mu + mu^2 / theta` by maximum likelihood, giving the same
estimates and standard errors as
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) in a
fraction of the time.
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
is the formula interface, whose fitted objects also work with the
methods for generalized linear models in 'stats';
[`glmnb_fit_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)
takes a design matrix and serves repeated fits inside simulation loops;
and
[`nbcontrast_fast`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md)
estimates the rate ratio of two groups, optionally adjusted for
covariates, in many simulated trials at once.
[`anova()`](https://rdrr.io/r/stats/anova.html) gives likelihood ratio
tests with theta re-estimated in every model.

## See also

Useful links:

- <https://github.com/gosukehommaEX/FastNB>

- Report bugs at <https://github.com/gosukehommaEX/FastNB/issues>

## Author

**Maintainer**: Gosuke Homma <my.name.is.gosuke@gmail.com>
([ORCID](https://orcid.org/0000-0002-6854-5627))

Authors:

- Gosuke Homma <my.name.is.gosuke@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-6854-5627))
