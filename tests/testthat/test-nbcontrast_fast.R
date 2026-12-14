test_that("every row matches the fit of glmnb_fast", {
  sim <- nb_test_trials()
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group, control = "C")
  expect_identical(nrow(res), 40L)
  for (r in c(1L, 7L, 23L)) {
    d <- data.frame(y = sim$count[r, ], e = sim$exposure[r, ],
                    g = factor(sim$group, levels = c("C", "T")))
    fit <- glmnb_fast(y ~ g + offset(log(e)), data = d)
    expect_equal(res$estimate[r], unname(coef(fit)[2]), tolerance = 1e-8)
    expect_equal(res$se[r], sqrt(vcov(fit)[2, 2]), tolerance = 1e-8)
    expect_equal(res$theta[r], fit$theta, tolerance = 1e-8)
    expect_equal(res$SE.theta[r], fit$SE.theta, tolerance = 1e-8)
    expect_equal(res$rate.control[r], exp(unname(coef(fit)[1])),
                 tolerance = 1e-8)
    expect_equal(res$statistic[r], res$estimate[r] / res$se[r])
  }
})

test_that("rows agree with MASS::glm.nb", {
  sim <- nb_test_trials(nsim = 5L)
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group)
  for (r in seq_len(5L)) {
    d <- data.frame(y = sim$count[r, ], e = sim$exposure[r, ],
                    g = factor(sim$group, levels = c("C", "T")))
    ref <- suppressWarnings(MASS::glm.nb(y ~ g + offset(log(e)), data = d))
    expect_equal(res$estimate[r], unname(coef(ref)[2]), tolerance = 1e-5)
    expect_equal(res$se[r], sqrt(vcov(ref)[2, 2]), tolerance = 1e-5)
    expect_equal(res$theta[r], ref$theta, tolerance = 1e-5)
  }
})

test_that("the forms of exposure and count give the same results", {
  sim <- nb_test_trials(nsim = 3L)
  e <- sim$exposure[1, ]
  a <- nbcontrast_fast(sim$count, e, sim$group)
  b <- nbcontrast_fast(sim$count, matrix(e, 3, length(e), byrow = TRUE),
                       sim$group)
  expect_equal(a, b)
  single <- nbcontrast_fast(sim$count[2, ], e, sim$group)
  expect_equal(single$estimate, a$estimate[2])
  one <- nbcontrast_fast(sim$count, 1, sim$group)
  ones <- nbcontrast_fast(sim$count, rep(1, ncol(sim$count)), sim$group)
  expect_equal(one, ones)
})

test_that("the control group sets the sign of the log rate ratio", {
  sim <- nb_test_trials(nsim = 3L)
  a <- nbcontrast_fast(sim$count, sim$exposure, sim$group, control = "C")
  b <- nbcontrast_fast(sim$count, sim$exposure, sim$group, control = "T")
  expect_equal(a$estimate, -b$estimate, tolerance = 1e-8)
  expect_equal(a$se, b$se, tolerance = 1e-8)
})

test_that("a fixed theta matches glmnb_fast with the same theta", {
  sim <- nb_test_trials(nsim = 2L)
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group, theta = 0.8)
  d <- data.frame(y = sim$count[2, ], e = sim$exposure[2, ],
                  g = factor(sim$group, levels = c("C", "T")))
  fit <- glmnb_fast(y ~ g + offset(log(e)), data = d, theta = 0.8)
  expect_equal(res$estimate[2], unname(coef(fit)[2]), tolerance = 1e-8)
  expect_equal(res$se[2], sqrt(vcov(fit)[2, 2]), tolerance = 1e-8)
  expect_true(all(res$theta == 0.8))
  expect_true(all(is.na(res$SE.theta)))
})

test_that("a group without events gives NA", {
  sim <- nb_test_trials(nsim = 2L)
  count <- sim$count
  count[1, sim$group == "T"] <- 0
  res <- nbcontrast_fast(count, sim$exposure, sim$group)
  expect_true(is.na(res$estimate[1]))
  expect_identical(res$status[1], "no events in a group")
  expect_false(res$converged[1])
  expect_false(is.na(res$estimate[2]))
})

test_that("invalid inputs are rejected", {
  sim <- nb_test_trials(nsim = 2L)
  expect_error(nbcontrast_fast(-sim$count, 1, sim$group), "non-negative")
  expect_error(nbcontrast_fast(sim$count, 1, sim$group[-1]), "'group'")
  expect_error(nbcontrast_fast(sim$count, 1, rep("A", 60)), "two distinct")
  expect_error(nbcontrast_fast(sim$count, 1, sim$group, control = "X"),
               "'control'")
  expect_error(nbcontrast_fast(sim$count, 0, sim$group), "'exposure'")
  expect_error(nbcontrast_fast(sim$count, c(1, 2), sim$group), "'exposure'")
  expect_error(nbcontrast_fast(sim$count, sim$exposure[, -1], sim$group),
               "dimensions")
})

test_that("covariates give the adjusted fit of glmnb_fast in every row", {
  sim <- nb_test_trials(nsim = 6L)
  set.seed(5)
  n <- ncol(sim$count)
  stratum <- rep(c("a", "b", "c"), length.out = n)
  age <- stats::rnorm(n)
  baseline <- matrix(stats::rpois(6L * n, 2), 6L, n)
  cv <- list(stratum = stratum, age = age, baseline = log1p(baseline))
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group, control = "C",
                         covariates = cv)
  expect_true(all(res$converged))
  for (r in c(1L, 4L, 6L)) {
    d <- data.frame(y = sim$count[r, ], e = sim$exposure[r, ],
                    g = factor(sim$group, levels = c("C", "T")),
                    s = stratum, age = age, b = log1p(baseline[r, ]))
    fit <- glmnb_fast(y ~ g + s + age + b + offset(log(e)), data = d)
    expect_equal(res$estimate[r], unname(coef(fit)[2]), tolerance = 1e-8)
    expect_equal(res$se[r], sqrt(vcov(fit)[2, 2]), tolerance = 1e-8)
    expect_equal(res$theta[r], fit$theta, tolerance = 1e-8)
    expect_equal(res$SE.theta[r], fit$SE.theta, tolerance = 1e-6)
    expect_equal(res$rate.control[r], exp(unname(coef(fit)[1])),
                 tolerance = 1e-8)
    expect_equal(res$rate.treatment[r], exp(sum(coef(fit)[1:2])),
                 tolerance = 1e-8)
    ref <- suppressWarnings(
      MASS::glm.nb(y ~ g + s + age + b + offset(log(e)), data = d))
    expect_equal(res$estimate[r], unname(coef(ref)[2]), tolerance = 1e-5)
    expect_equal(res$se[r], sqrt(vcov(ref)[2, 2]), tolerance = 1e-5)
  }
})

test_that("covariates in a data frame and a fixed theta are accepted", {
  sim <- nb_test_trials(nsim = 3L)
  n <- ncol(sim$count)
  cv <- data.frame(s = factor(rep(c("u", "v"), length.out = n)),
                   z = seq_len(n) / n)
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group,
                         covariates = cv, theta = 0.9)
  d <- data.frame(y = sim$count[3, ], e = sim$exposure[3, ],
                  g = factor(sim$group, levels = c("C", "T")), cv)
  fit <- glmnb_fast(y ~ g + s + z + offset(log(e)), data = d, theta = 0.9)
  expect_equal(res$estimate[3], unname(coef(fit)[2]), tolerance = 1e-8)
  expect_equal(res$se[3], sqrt(vcov(fit)[2, 2]), tolerance = 1e-8)
  expect_true(all(is.na(res$SE.theta)))
})

test_that("a covariate collinear in one row gives NA in that row", {
  sim <- nb_test_trials(nsim = 3L)
  z <- matrix(stats::runif(length(sim$count)), nrow(sim$count))
  z[2, ] <- 1
  res <- nbcontrast_fast(sim$count, sim$exposure, sim$group,
                         covariates = list(z = z))
  expect_identical(res$status[2], "singular information")
  expect_true(is.na(res$estimate[2]))
  expect_false(anyNA(res$estimate[-2]))
})

test_that("invalid covariates are rejected", {
  sim <- nb_test_trials(nsim = 2L)
  n <- ncol(sim$count)
  nbc <- function(cv) nbcontrast_fast(sim$count, 1, sim$group,
                                      covariates = cv)
  expect_error(nbc(stats::rnorm(n)), "list or a data frame")
  expect_error(nbc(list(a = stats::rnorm(n - 1))), "covariate 'a'")
  expect_error(nbc(list(stats::rnorm(n - 1))), "covariate 'covariate 1'")
  expect_error(nbc(list(a = c(NA, stats::rnorm(n - 1)))), "missing")
  expect_error(nbc(list(a = rep("x", n))), "two distinct")
  expect_error(nbc(list(a = matrix(1, 3, n))), "dimensions")
  expect_error(nbc(list(a = list(1))), "numeric vector or matrix")
  expect_error(nbc(list(a = as.numeric(sim$group == "T"))), "collinear")
})
