# Rate Ratio of Two Groups in Many Simulated Trials

Fits the negative binomial model with a rate for each of two groups, a
common theta, an offset for the exposure and optional covariates to each
row of a matrix of counts, and returns the estimated log rate ratio, its
standard error and the Wald statistic for every row. Each row is one
simulated trial, so a whole simulation study is analysed by one call.
The estimates of every row are those of
`MASS::glm.nb(count ~ group + offset(log(exposure)))`, or of
`MASS::glm.nb(count ~ group + covariates + offset(log(exposure)))` when
covariates are given.

## Usage

``` r
nbcontrast_fast(
  count,
  exposure = 1,
  group,
  control = NULL,
  covariates = NULL,
  theta = NULL,
  fit.control = glm.control()
)
```

## Arguments

- count:

  A numeric matrix of non-negative counts with one row per simulated
  trial and one column per subject, or a vector of counts for a single
  trial.

- exposure:

  Positive exposures (follow-up times): a single number for all
  subjects, a vector with one value per column of `count`, or a matrix
  of the same dimensions as `count`. Defaults to 1.

- group:

  A vector of group labels with one value per column of `count`, taking
  exactly two distinct values.

- control:

  The label in `group` of the control group. Defaults to the first of
  the sorted distinct values of `group`.

- covariates:

  An optional list or data frame of covariates (see Details); `NULL`
  (default) fits the two rates only.

- theta:

  An optional single positive number. When given, theta is held at this
  value (a known dispersion); `NULL` (default) estimates it in every
  row.

- fit.control:

  A list with elements `epsilon` and `maxit`, as returned by
  [`glm.control()`](https://rdrr.io/r/stats/glm.control.html) (default);
  see
  [`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md).

## Value

A data frame with one row per row of `count` and columns

- `estimate`:

  Estimated log rate ratio (treatment / control), adjusted for the
  covariates when they are given.

- `se`:

  Its standard error.

- `statistic`:

  The Wald statistic `estimate / se`.

- `theta`:

  Estimate (or fixed value) of theta.

- `SE.theta`:

  Standard error of the estimate of theta (`NA` when theta is fixed).

- `rate.control`, `rate.treatment`:

  Estimated event rates per unit of exposure in the two groups; with
  covariates, the rates at zero values of the numeric covariates and the
  first levels of the factors.

- `iter`:

  Number of Newton iterations.

- `converged`:

  Logical; whether the iteration converged.

- `status`:

  `"converged"`, `"iteration limit reached"`, `"step halving failed"`,
  `"singular information"` or `"no events in a group"`.

## Details

The model of
[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
is fitted with an intercept, the indicator of the treatment group (every
value of `group` other than `control`) and the covariates, so that the
coefficient of the indicator is the log rate ratio of the treatment
group to the control group, adjusted for the covariates. Without
covariates, the starting values are the Poisson estimates, the
logarithms of the ratios of the total count to the total exposure in
each group; with covariates, they are found as in
[`glmnb_fit_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md).
When a group has no event in a row, the estimate of its rate is 0 and
the log rate ratio is infinite; the row then has `NA` estimates and the
status `"no events in a group"`. A row whose covariates are collinear
with the intercept and the group indicator (for example a covariate that
is constant in that row) has `NA` estimates and the status
`"singular information"`. The standard error is the one that
`vcov(MASS::glm.nb(...))` gives, from the expected information with
theta held at its estimate (or at the value `theta` when it is given).

Covariates are given as a list (or a data frame) whose elements are

- numeric vectors with one value per column of `count`, for a covariate
  that is the same in every row (every simulated trial);

- factors or character vectors with one value per column of `count`,
  such as a stratification factor of the design, expanded to the
  indicators of their levels other than the first (treatment contrasts);

- numeric matrices of the same dimensions as `count`, for a covariate
  that varies between rows, such as a baseline count simulated with each
  trial. A categorical covariate that varies between rows is given as
  one matrix of 0/1 indicators per level other than the reference level.

## See also

[`glmnb_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md),
[`glmnb_fit_fast`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)

## Examples

``` r
set.seed(1)
nsim <- 1000
group <- rep(c("C", "T"), each = 50)
exposure <- matrix(runif(nsim * 100, 0.5, 1), nsim, 100)
mu <- exposure * rep(ifelse(group == "C", 1.2, 0.8), each = nsim)
count <- matrix(rnbinom(nsim * 100, size = 0.8, mu = mu), nsim, 100)
res <- nbcontrast_fast(count, exposure, group, control = "C")
head(res)
#>     estimate        se  statistic     theta  SE.theta rate.control
#> 1 -0.7349856 0.3692811 -1.9903147 0.4934543 0.1658810    1.5122750
#> 2  0.1816486 0.3396422  0.5348233 0.7348689 0.2934569    0.7946528
#> 3 -0.5129569 0.3056413 -1.6782969 1.0406298 0.4268240    1.3042548
#> 4 -0.7604275 0.3447520 -2.2057232 0.7251896 0.2553987    1.3203642
#> 5 -1.1206758 0.3662554 -3.0598202 0.6024747 0.2146852    1.6464739
#> 6 -0.8590643 0.3490464 -2.4611752 1.0660930 0.5820163    1.0751474
#>   rate.treatment iter converged    status
#> 1      0.7251546    4      TRUE converged
#> 2      0.9529418    4      TRUE converged
#> 3      0.7808868    5      TRUE converged
#> 4      0.6172261    4      TRUE converged
#> 5      0.5368483    4      TRUE converged
#> 6      0.4553875    5      TRUE converged
# Power of the two-sided Wald test at the 5% level
mean(abs(res$statistic) > qnorm(0.975), na.rm = TRUE)
#> [1] 0.271

# Adjusted for a stratification factor and a baseline count that is
# simulated with each trial
stratum <- rep(c("a", "b"), 50)
baseline <- matrix(rnbinom(nsim * 100, size = 0.8, mu = 1), nsim, 100)
count2 <- matrix(rnbinom(nsim * 100, size = 0.8,
                         mu = mu * exp(0.3 * log1p(baseline))), nsim, 100)
res2 <- nbcontrast_fast(count2, exposure, group, control = "C",
                        covariates = list(stratum = stratum,
                                          baseline = log1p(baseline)))
head(res2)
#>      estimate        se   statistic     theta  SE.theta rate.control
#> 1 -0.42621360 0.2827224 -1.50753378 1.6085890 0.7938737    0.6942785
#> 2 -0.61425048 0.3490743 -1.75965541 0.6042801 0.1890298    1.0319478
#> 3 -0.01454426 0.2695481 -0.05395794 1.3257471 0.5240162    0.9812923
#> 4 -0.67700138 0.3085295 -2.19428433 1.1562748 0.4654954    1.1058622
#> 5 -0.96775485 0.3318620 -2.91613664 0.7628769 0.2825050    2.0190574
#> 6 -0.46821312 0.3642949 -1.28525843 0.5926083 0.2267885    1.0975482
#>   rate.treatment iter converged    status
#> 1      0.4533478    5      TRUE converged
#> 2      0.5583315    4      TRUE converged
#> 3      0.9671234    5      TRUE converged
#> 4      0.5619311    5      TRUE converged
#> 5      0.7671107    4      TRUE converged
#> 6      0.6871970    4      TRUE converged
```
