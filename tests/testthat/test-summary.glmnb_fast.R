test_that("the summary table matches that of MASS::glm.nb", {
  f <- Days ~ Sex / (Age + Eth * Lrn)
  s <- summary(glmnb_fast(f, data = MASS::quine))
  r <- summary(MASS::glm.nb(f, data = MASS::quine))
  expect_s3_class(s, "summary.glmnb_fast")
  expect_equal(s$coefficients, r$coefficients, tolerance = 1e-6)
  expect_identical(s$dispersion, 1)
  expect_equal(s$deviance, r$deviance, tolerance = 1e-7)
  expect_equal(s$aic, r$aic, tolerance = 1e-10)
  expect_identical(s$df, r$df)
})

test_that("aliased coefficients are left out of the table", {
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  s <- summary(glmnb_fast(y ~ x + x2 + grp, data = d))
  expect_identical(rownames(s$coefficients), c("(Intercept)", "x", "grp"))
  expect_identical(unname(s$aliased), c(FALSE, FALSE, TRUE, FALSE))
})
