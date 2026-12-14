test_that("confint gives Wald intervals", {
  fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
  ci <- confint(fit)
  se <- sqrt(diag(vcov(fit)))
  expect_identical(colnames(ci), c("2.5 %", "97.5 %"))
  expect_equal(ci[, 1], coef(fit) - stats::qnorm(0.975) * se)
  expect_equal(ci[, 2], coef(fit) + stats::qnorm(0.975) * se)
  ref <- MASS::glm.nb(Days ~ Sex + Age, data = MASS::quine)
  expect_equal(ci, stats::confint.default(ref), tolerance = 1e-6)
  ci90 <- confint(fit, "SexM", level = 0.9)
  expect_identical(dim(ci90), c(1L, 2L))
  expect_identical(colnames(ci90), c("5 %", "95 %"))
  expect_equal(confint(fit, 2), confint(fit, "SexM"))
})

test_that("aliased coefficients get NA limits and bad inputs are rejected", {
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  fit <- glmnb_fast(y ~ x + x2 + grp, data = d)
  expect_true(all(is.na(confint(fit)["x2", ])))
  expect_error(confint(fit, level = 1.5), "'level'")
  expect_error(confint(fit, "nothing"), "'parm'")
})
