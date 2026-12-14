# Introduction to FastNB

``` r

library(FastNB)
```

## The model

FastNB fits the negative binomial regression model in which the count
$`y_i`$ has mean $`\mu_i`$ and variance $`\mu_i + \mu_i^2 / \theta`$,
with $`\log \mu_i = x_i^\top \beta + o_i`$ for an offset $`o_i`$. This
is the model of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) with its
default log link. The package gives the same estimates, standard errors
and fitted objects as
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), and
computes them much faster. It has three functions:

- [`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md):
  the formula interface, with the arguments of
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html);
- [`glmnb_fit_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md):
  the same fit from a design matrix, for repeated fits inside simulation
  loops;
- [`nbcontrast_fast()`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md):
  the rate ratio of two groups estimated in every row of a matrix of
  counts, that is, in every trial of a simulation study.

## The formula interface

The example of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) on the
`quine` data:

``` r

fit <- glmnb_fast(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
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
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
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
```

The same model fitted by
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) gives the
same estimates:

``` r

ref <- MASS::glm.nb(Days ~ Sex / (Age + Eth * Lrn), data = MASS::quine)
agree <- c(
  coefficients = max(abs(coef(fit) - coef(ref))),
  standard_errors = max(abs(sqrt(diag(vcov(fit))) - sqrt(diag(vcov(ref))))),
  theta = abs(fit$theta - ref$theta),
  twice_loglik = abs(fit$twologlik - ref$twologlik)
)
signif(agree, 2)
#>    coefficients standard_errors           theta    twice_loglik 
#>         4.8e-08         1.2e-09         2.5e-09         2.5e-12
```

The fitted object has the components of a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), so that
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`deviance()`](https://rdrr.io/r/stats/deviance.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) work as usual.
[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald
intervals.

``` r

predict(fit, newdata = MASS::quine[1:3, ], type = "response")
#>        1        2        3 
#> 16.16249 16.16249 16.16249
exp(confint(fit, "SexM"))
#>         2.5 %   97.5 %
#> SexM 0.286339 1.349547
```

The argument `theta` holds theta at a given value, and `init.theta` and
`start` give starting values.

[`anova()`](https://rdrr.io/r/stats/anova.html) gives likelihood ratio
tests. For one fit, the terms are added one at a time and theta is
re-estimated in every model of the sequence (the method for
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) holds theta
at its final estimate instead); for several fits, the nested models are
compared as by the method for
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html).

``` r

fit_main <- glmnb_fast(Days ~ Sex + Age + Eth + Lrn, data = MASS::quine)
anova(fit_main)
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
#> Lrn  1.2749  1   2.5017       139      -1093.2 0.1137250    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
anova(glmnb_fast(Days ~ Sex + Age, data = MASS::quine), fit_main)
#> Likelihood ratio tests of negative binomial models
#> 
#> Model 1: Days ~ Sex + Age
#> Model 2: Days ~ Sex + Age + Eth + Lrn
#>    theta Resid. Df 2 x log-lik. Df LR stat.  Pr(>Chi)    
#> 1 1.1474       141      -1107.8                          
#> 2 1.2749       139      -1093.2  2   14.662 0.0006549 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Speed

[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) alternates
between a complete iteratively reweighted least squares fit of the
coefficients for a fixed theta and a Newton iteration for theta for
fixed coefficients, all written in R. FastNB updates the coefficients
and the logarithm of theta together by Newton steps in C++, and computes
the sums of the digamma and trigamma functions that the estimation of
theta needs from the frequencies of the counts: for integer counts,

``` math
\sum_i \{\psi(y_i + \theta) - \psi(\theta)\} = \sum_{j \ge 0}
\frac{W_j}{\theta + j}, \qquad W_j = \#\{i : y_i > j\},
```

so that no special function is evaluated in the iteration.

A small comparison on simulated data with 500 observations and five
coefficients (the times depend on the computer):

``` r

set.seed(1)
n <- 500
d <- data.frame(x = rnorm(n), g = factor(sample(letters[1:4], n, TRUE)),
                e = runif(n, 0.5, 2))
d$y <- rnbinom(n, size = 1, mu = d$e * exp(0.5 + 0.3 * d$x))
X <- model.matrix(~ x + g, d)
reps <- 20
time_per_fit <- function(expr) {
  expr <- substitute(expr)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) eval(expr)
  (proc.time()[["elapsed"]] - t0) / reps * 1000
}
times <- c(
  glm.nb = time_per_fit(MASS::glm.nb(y ~ x + g + offset(log(e)), data = d)),
  glmnb_fast = time_per_fit(glmnb_fast(y ~ x + g + offset(log(e)),
                                       data = d)),
  glmnb_fit_fast = time_per_fit(glmnb_fit_fast(X, d$y, offset = log(d$e)))
)
round(times, 2)
#>         glm.nb     glmnb_fast glmnb_fit_fast 
#>           8.35           1.10           0.10
```

Here a fit of
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) took 8.4
milliseconds,
[`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
took 1.1 milliseconds and
[`glmnb_fit_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)
took 0.1 milliseconds. Most of the time of
[`glmnb_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fast.md)
is spent building the model frame and the fitted object, so
[`glmnb_fit_fast()`](https://gosukehommaex.github.io/FastNB/reference/glmnb_fit_fast.md)
is the function to use inside a simulation loop.

## Many trials at once

In a simulation study of a two-group trial with a count endpoint, every
simulated trial is analysed by the negative binomial model with the
treatment group as the covariate and the logarithm of the follow-up time
as the offset.
[`nbcontrast_fast()`](https://gosukehommaex.github.io/FastNB/reference/nbcontrast_fast.md)
takes the counts of all trials as a matrix with one row per trial:

``` r

set.seed(2)
nsim <- 2000
group <- rep(c("control", "treatment"), each = 60)
follow_up <- matrix(runif(nsim * 120, 0.5, 1), nsim, 120)
rate <- ifelse(group == "control", 1.5, 1.0)
count <- matrix(rnbinom(nsim * 120, size = 0.8,
                        mu = follow_up * rep(rate, each = nsim)),
                nsim, 120)
res <- nbcontrast_fast(count, follow_up, group, control = "control")
head(res, 3)
#>      estimate        se  statistic     theta  SE.theta rate.control
#> 1 -0.98625417 0.2949639 -3.3436439 1.0861211 0.4167224     1.489945
#> 2 -0.35717980 0.3050593 -1.1708537 0.6486742 0.1970352     1.292019
#> 3  0.04612551 0.2792468  0.1651783 0.7741654 0.2272810     1.258426
#>   rate.treatment iter converged    status
#> 1      0.5557065    5      TRUE converged
#> 2      0.9039571    4      TRUE converged
#> 3      1.3178315    4      TRUE converged
power <- mean(res$statistic < qnorm(0.025), na.rm = TRUE)
```

The simulated power of the one-sided test at the 2.5% level is 0.32 from
2000 trials. Rows whose counts show no overdispersion have an estimate
of theta that grows without bound; as with
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), the
iteration then stops at the iteration limit (the column `converged` is
`FALSE`) and the estimates are close to those of the Poisson model.

Covariates are given as a list. A numeric vector or a factor with one
value per subject is the same in every trial, such as a stratification
factor of the design; a matrix like `count` varies between trials, such
as a baseline count simulated with each trial. The estimate is then the
log rate ratio adjusted for the covariates:

``` r

stratum <- rep(c("low", "high"), 60)
baseline <- matrix(rnbinom(nsim * 120, size = 0.8, mu = 2), nsim, 120)
mu_adj <- follow_up * rep(rate * ifelse(stratum == "high", 1.5, 1),
                          each = nsim) * exp(0.3 * log1p(baseline))
count_adj <- matrix(rnbinom(nsim * 120, size = 0.8, mu = mu_adj), nsim, 120)
res_adj <- nbcontrast_fast(count_adj, follow_up, group, control = "control",
                           covariates = list(stratum = stratum,
                                             baseline = log1p(baseline)))
head(res_adj, 3)
#>      estimate        se  statistic     theta  SE.theta rate.control
#> 1 -0.06732254 0.2204851 -0.3053382 1.5924964 0.5033548     1.211668
#> 2 -0.23079254 0.2621255 -0.8804659 0.7327775 0.1655350     1.931348
#> 3 -0.33998164 0.2337545 -1.4544390 1.1260236 0.3119424     2.522874
#>   rate.treatment iter converged    status
#> 1       1.132781    5      TRUE converged
#> 2       1.533305    4      TRUE converged
#> 3       1.795740    4      TRUE converged
power_adj <- mean(res_adj$statistic < qnorm(0.025), na.rm = TRUE)
```

The simulated power of the adjusted test is 0.376.
