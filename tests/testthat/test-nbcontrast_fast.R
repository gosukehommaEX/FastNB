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
