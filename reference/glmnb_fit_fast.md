# Fast Negative Binomial Regression from a Design Matrix

Fits the negative binomial regression model with a log link to a design
matrix and a response vector, without the model frame and the fitted
object that
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
builds. It is meant for repeated fits inside simulation loops, where the
design matrix is formed once. The estimates are those of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
and [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

## Usage

``` r
glmnb_fit_fast(
  x,
  y,
  offset = NULL,
  weights = NULL,
  theta = NULL,
  init.theta = NULL,
  start = NULL,
  control = glm.control()
)
```

## Arguments

- x:

  A numeric design matrix with one row per observation and full column
  rank. Include a column of ones for an intercept.

- y:

  A numeric vector of non-negative responses (counts), one per row of
  `x`.

- offset:

  An optional numeric vector of offsets on the log scale (for example
  `log(exposure)`). `NULL` (default) means no offset.

- weights:

  An optional numeric vector of non-negative prior weights. `NULL`
  (default) gives every observation weight 1.

- theta:

  An optional single positive number. When given, theta is held at this
  value and only the coefficients are estimated. `NULL` (default)
  estimates theta.

- init.theta:

  An optional single positive starting value of theta. `NULL` (default)
  uses the moment estimator of
  [`MASS::theta.ml()`](https://rdrr.io/pkg/MASS/man/theta.md.html) at
  the starting fit.

- start:

  An optional numeric vector of starting values of the coefficients.
  `NULL` (default) uses one weighted least squares step of the Poisson
  model.

- control:

  A list with elements `epsilon` (convergence tolerance) and `maxit`
  (largest number of iterations), as returned by
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html) (default).

## Value

A list with elements

- `coefficients`:

  Named vector of the estimated coefficients.

- `vcov`:

  Their covariance matrix, the inverse of the expected information with
  theta held at its estimate (as in `vcov(MASS::glm.nb(...))`).

- `theta`:

  Estimate (or fixed value) of theta.

- `SE.theta`:

  Standard error of the estimate of theta, from the observed information
  at the fitted means (as in
  [`MASS::theta.ml()`](https://rdrr.io/pkg/MASS/man/theta.md.html));
  `NA` when theta is fixed.

- `twologlik`:

  Twice the maximized log-likelihood.

- `fitted.values`:

  Fitted means.

- `iter`:

  Number of Newton iterations.

- `converged`:

  Logical; whether the iteration converged.

- `status`:

  `"converged"`, `"iteration limit reached"`, `"step halving failed"`,
  `"singular information"` or `"non-finite starting values"`. The
  estimates are `NA` in the last two cases.

## Details

The model and the algorithm are described in
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md).
The design matrix must have full column rank; unlike
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md),
no column is dropped when it does not. The function gives no warning
when the iteration does not converge; the element `converged` of the
result says whether it did.

## See also

[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md),
[`nbcontrast_fast`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md)

## Examples

``` r
set.seed(1)
n <- 200
x <- cbind(1, rbinom(n, 1, 0.5), rnorm(n))
exposure <- runif(n, 0.5, 1.5)
y <- rnbinom(n, size = 1.5, mu = exposure * exp(x %*% c(0.2, -0.5, 0.3)))
fit <- glmnb_fit_fast(x, y, offset = log(exposure))
fit$coefficients
#>         x1         x2         x3 
#> -0.0765919 -0.3534703  0.3397580 
fit$theta
#> [1] 1.266888
```
