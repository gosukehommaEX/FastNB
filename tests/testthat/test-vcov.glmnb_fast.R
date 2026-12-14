test_that("vcov matches MASS::glm.nb and handles aliased coefficients", {
  fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
  ref <- MASS::glm.nb(Days ~ Sex + Age, data = MASS::quine)
  expect_equal(vcov(fit), vcov(ref), tolerance = 1e-6)
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  fit2 <- glmnb_fast(y ~ x + x2 + grp, data = d)
  expect_identical(dim(vcov(fit2)), c(3L, 3L))
  full <- vcov(fit2, complete = TRUE)
  expect_identical(dim(full), c(4L, 4L))
  expect_true(all(is.na(full["x2", ])))
  expect_equal(full[c(1, 2, 4), c(1, 2, 4)], vcov(fit2))
})
