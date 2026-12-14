test_that("the printed summary has the layout of MASS::glm.nb", {
  fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
  out <- capture.output(res <- print(summary(fit)))
  expect_s3_class(res, "summary.glmnb_fast")
  expect_true(any(grepl("Pr(>|z|)", out, fixed = TRUE)))
  expect_true(any(grepl("Negative Binomial(", out, fixed = TRUE)))
  expect_true(any(grepl("Residual deviance:", out, fixed = TRUE)))
  expect_true(any(grepl("Std. Err.:", out, fixed = TRUE)))
  expect_true(any(grepl("2 x log-likelihood:", out, fixed = TRUE)))
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  aliased <- summary(glmnb_fast(y ~ x + x2, data = d))
  expect_output(print(aliased), "1 not defined because of singularities")
})
