# Fast Negative Binomial Regression

Fits the negative binomial regression model with a log link by maximum
likelihood. The arguments, the estimates, the standard errors and the
fitted object follow
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), so that
the methods for generalized linear models in 'stats'
([`predict()`](https://rdrr.io/r/stats/predict.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`deviance()`](https://rdrr.io/r/stats/deviance.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html)) work on the result. The fit
is computed in 'C++' and is much faster than
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
glmnb_fast(
  formula,
  data,
  weights,
  subset,
  na.action,
  offset,
  start = NULL,
  init.theta = NULL,
  theta = NULL,
  control = glm.control(),
  model = TRUE,
  x = FALSE,
  y = TRUE,
  contrasts = NULL
)
```

## Arguments

- formula:

  A model formula, as for
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), such as
  `y ~ x + offset(log(exposure))`.

- data:

  An optional data frame containing the variables in the model.

- weights:

  An optional vector of non-negative prior weights.

- subset:

  An optional vector specifying a subset of observations to be used.

- na.action:

  A function that indicates what should happen when the data contain
  `NA`s; see [`glm`](https://rdrr.io/r/stats/glm.html).

- offset:

  An optional vector of offsets on the log scale, added to those given
  by [`offset()`](https://rdrr.io/r/stats/offset.html) terms in the
  formula.

- start:

  An optional numeric vector of starting values of the coefficients, one
  per column of the model matrix.

- init.theta:

  An optional single positive starting value of theta.

- theta:

  An optional single positive number. When given, theta is held at this
  value and only the coefficients are estimated, which gives the fit of
  `glm(family = MASS::negative.binomial(theta))` with the dispersion
  parameter taken to be 1 (as in `summary(fit, dispersion = 1)` for that
  fit). `NULL` (default) estimates theta.

- control:

  A list with elements `epsilon` (convergence tolerance) and `maxit`
  (largest number of iterations), as returned by
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html) (default).

- model:

  Logical; whether the model frame is returned.

- x:

  Logical; whether the model matrix is returned.

- y:

  Logical; whether the response is returned.

- contrasts:

  An optional list of contrasts for the factors; see
  [`model.matrix`](https://rdrr.io/r/stats/model.matrix.html).

## Value

An object of class `c("glmnb_fast", "glm", "lm")` with the components of
the value of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html):
`coefficients`, `residuals` (working residuals), `fitted.values`,
`rank`, `family` (`MASS::negative.binomial(theta)`),
`linear.predictors`, `deviance`, `aic` (`-twologlik + 2 * rank + 2`, or
without the last 2 when theta is fixed), `null.deviance`, `iter`,
`weights` (working weights), `prior.weights`, `df.residual`, `df.null`,
`y`, `converged`, `boundary`, `model`, `call`, `formula`, `terms`,
`data`, `offset`, `control`, `method`, `contrasts`, `xlevels`, `qr` (the
QR decomposition of the model matrix scaled by the square roots of the
working weights), `theta`, `SE.theta` (`NA` when theta is fixed) and
`twologlik`, and in addition `cov.unscaled` (the covariance matrix of
the estimated coefficients), `fixed.theta` (logical) and `status`. A
warning is given when the iteration does not converge. The methods
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html) and
[`confint()`](https://rdrr.io/r/stats/confint.html) have versions for
this class; the other methods are those for `"glm"` objects.

## Details

The count y_i of observation i has the negative binomial distribution
with mean mu_i and variance mu_i + mu_i^2 / theta, where log(mu_i) =
x_i' beta + offset_i. With prior weights w_i, the log-likelihood is

`l(beta, theta) = sum_i w_i {lgamma(y_i + theta) - lgamma(theta) - lgamma(y_i + 1) + theta log(theta) + y_i log(mu_i) - (y_i + theta) log(theta + mu_i)}`,

as in [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) alternates
between a full iteratively reweighted least squares fit of beta with
theta held fixed ([`glm.fit()`](https://rdrr.io/r/stats/glm.html)) and a
Newton iteration for theta with beta held fixed
([`MASS::theta.ml()`](https://rdrr.io/pkg/MASS/man/theta.md.html)),
until both settle. This function instead updates beta and phi =
log(theta) together, by Newton steps on the joint log-likelihood. The
step is halved when the log-likelihood would decrease. When the negative
Hessian is not positive definite (far from the maximum), the step for
beta is the Fisher scoring step and the step for phi is a Newton step if
the log-likelihood is concave in phi and a unit step uphill otherwise.
Steps for phi are bounded by 5 in absolute value.

The terms of the log-likelihood and its derivatives in theta that
involve lgamma(y_i + theta), digamma(y_i + theta) and trigamma(y_i +
theta) are computed from the frequencies of the counts. For integer
counts, lgamma(y + theta) - lgamma(theta) is the sum of log(theta + j)
over j = 0, ..., y - 1, so that, with W_j the summed weight of the
observations with y_i \> j, the sum over observations of the differences
of the digamma functions is the sum over j of W_j / (theta + j), and
similarly for the other two functions. One evaluation then takes time in
proportion to the largest count instead of the number of observations
and needs no special function. When the counts are large compared with
the number of their distinct values, or are not integers, the special
functions are evaluated once per distinct value instead.

Starting values are one weighted least squares step of the Poisson model
from mu = y + 0.1 (the start of `glm(family = poisson)`) unless `start`
is given, and the moment estimator of theta used by
[`MASS::theta.ml()`](https://rdrr.io/pkg/MASS/man/theta.md.html) at that
fit unless `init.theta` is given. The iteration stops when the relative
change in the log-likelihood is at most `control$epsilon` and no
parameter changes by more than `sqrt(control$epsilon) / 100`, or after
`control$maxit` iterations.

The covariance matrix of the coefficients is the inverse of the expected
information X' W X with W = w mu theta / (theta + mu) at the estimates,
which is the matrix that `vcov(MASS::glm.nb(...))` reports, so that the
uncertainty of theta is not propagated. The standard error of theta is
the inverse square root of the observed information for theta at the
fitted means.
[`MASS::theta.ml()`](https://rdrr.io/pkg/MASS/man/theta.md.html)
evaluates the same information at the value of theta one Newton step
before its last one, so the two standard errors of theta usually differ
in the fifth significant digit.

Columns of the design matrix that are linearly dependent on earlier
columns are dropped, and their coefficients are `NA`, as in
[`glm()`](https://rdrr.io/r/stats/glm.html). Only the log link is
available.

## References

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th edition. Springer, New York.

## See also

[`glmnb_fit_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md),
[`nbcontrast_fast`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md),
[`summary.glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/summary.glmnb_fast.md)

## Examples

``` r
fit <- glmnb_fast(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
fit
#> 
#> Call:  glmnb_fast(formula = Days ~ Sex/(Age + Eth * Lrn), data = MASS::quine)
#> 
#> Coefficients:
#>     (Intercept)             SexM       SexF:AgeF1       SexM:AgeF1  
#>         3.01919         -0.47541         -0.70887         -0.72373  
#>      SexF:AgeF2       SexM:AgeF2       SexF:AgeF3       SexM:AgeF3  
#>        -0.61486          0.62842         -0.34235          1.15084  
#>       SexF:EthN        SexM:EthN       SexF:LrnSL       SexM:LrnSL  
#>        -0.07312         -0.67899          0.94358          0.23891  
#> SexF:EthN:LrnSL  SexM:EthN:LrnSL  
#>        -1.35849          0.76142  
#> 
#> Degrees of Freedom: 145 Total (i.e. Null);  132 Residual
#> Null Deviance:       234.6 
#> Residual Deviance: 167.6     AIC: 1093 
#> Theta: 1.598  
summary(fit)
#> 
#> Call:
#> glmnb_fast(formula = Days ~ Sex/(Age + Eth * Lrn), data = MASS::quine)
#> 
#> Coefficients:
#>                 Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)      3.01919    0.29706  10.163  < 2e-16 ***
#> SexM            -0.47541    0.39550  -1.202 0.229355    
#> SexF:AgeF1      -0.70887    0.32321  -2.193 0.028290 *  
#> SexM:AgeF1      -0.72373    0.33048  -2.190 0.028527 *  
#> SexF:AgeF2      -0.61486    0.37141  -1.655 0.097826 .  
#> SexM:AgeF2       0.62842    0.27366   2.296 0.021655 *  
#> SexF:AgeF3      -0.34235    0.32717  -1.046 0.295388    
#> SexM:AgeF3       1.15084    0.31385   3.667 0.000246 ***
#> SexF:EthN       -0.07312    0.26539  -0.276 0.782908    
#> SexM:EthN       -0.67899    0.25631  -2.649 0.008072 ** 
#> SexF:LrnSL       0.94358    0.32246   2.926 0.003432 ** 
#> SexM:LrnSL       0.23891    0.33553   0.712 0.476443    
#> SexF:EthN:LrnSL -1.35849    0.37719  -3.602 0.000316 ***
#> SexM:EthN:LrnSL  0.76142    0.44134   1.725 0.084483 .  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> (Dispersion parameter for Negative Binomial(1.598) family taken to be 1)
#> 
#>     Null deviance: 234.56  on 145  degrees of freedom
#> Residual deviance: 167.56  on 132  degrees of freedom
#> AIC: 1093
#> 
#> Number of Newton iterations: 4
#> 
#>               Theta: 1.598
#>           Std. Err.: 0.2129
#> 
#>  2 x log-likelihood: -1063.025

# The same fit by MASS::glm.nb()
ref <- MASS::glm.nb(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
all.equal(coef(fit), coef(ref), tolerance = 1e-6)
#> [1] TRUE
```
