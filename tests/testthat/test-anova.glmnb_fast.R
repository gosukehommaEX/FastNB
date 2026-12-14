test_that("sequential tests match independent fits of the sub-models", {
  # Expected values of the sub-models from Rpackage/python/expected_values.py
  # (cases D1, D2 and A).
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d)
  a <- anova(fit)
  expect_s3_class(a, "anova")
  expect_identical(rownames(a), c("NULL", "x", "grp"))
  expect_equal(a$theta, c(0.95947616509, 0.973258762137, 0.98907320213),
               tolerance = 1e-7)
  ll <- c(-138.065263406, -137.52498747, -137.18893725)
  expect_equal(a[["2 x log-lik."]], ll, tolerance = 1e-9)
  expect_equal(a[["LR stat."]], c(NA, diff(ll)), tolerance = 1e-7)
  expect_equal(a$Df, c(NA, 1, 1))
  expect_equal(a[["Resid. Df"]], c(29, 28, 27))
  expect_equal(a[["Pr(>Chi)"]],
               c(NA, pchisq(diff(ll), 1, lower.tail = FALSE)),
               tolerance = 1e-6)
})

test_that("the model with no coefficient matches an independent fit", {
  # Case D0 of Rpackage/python/expected_values.py.
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp - 1 + offset(log(expo)), data = d)
  a <- anova(fit)
  expect_identical(rownames(a), c("NULL", "x", "grp"))
  expect_equal(a$theta[1], 0.43264873302, tolerance = 1e-7)
  expect_equal(a[["2 x log-lik."]][1], -161.146715889, tolerance = 1e-9)
  expect_equal(a[["Resid. Df"]][1], 30)
})

test_that("sequential tests agree with nested fits of MASS::glm.nb", {
  q <- MASS::quine
  fit <- glmnb_fast(Days ~ Sex + Age + Eth, data = q)
  a <- anova(fit)
  ref <- list(MASS::glm.nb(Days ~ 1, data = q),
              MASS::glm.nb(Days ~ Sex, data = q),
              MASS::glm.nb(Days ~ Sex + Age, data = q),
              MASS::glm.nb(Days ~ Sex + Age + Eth, data = q))
  m <- do.call(anova, ref)
  expect_equal(a$theta, m$theta, tolerance = 1e-6)
  expect_equal(a[["2 x log-lik."]], m[["   2 x log-lik."]], tolerance = 1e-9)
  expect_equal(a[["LR stat."]][-1], m[["LR stat."]][-1], tolerance = 1e-7)
  expect_equal(a$Df[-1], m[["   df"]][-1])
})

test_that("weights are used in every sub-model", {
  d <- nb_test_data()
  fit <- glmnb_fast(y ~ x + grp + offset(log(expo)), data = d,
                    weights = wts)
  a <- anova(fit)
  # Case B of Rpackage/python/expected_values.py for the full model.
  expect_equal(a[["2 x log-lik."]][3], -195.954411431, tolerance = 1e-9)
  sub <- glmnb_fast(y ~ x + offset(log(expo)), data = d, weights = wts)
  expect_equal(a[["2 x log-lik."]][2], sub$twologlik, tolerance = 1e-9)
  expect_equal(a$theta[2], sub$theta, tolerance = 1e-7)
  expect_equal(a[["Resid. Df"]], c(23, 22, 21))
})

test_that("a fixed theta gives the likelihood ratio tests of glm", {
  q <- MASS::quine
  fit <- glmnb_fast(Days ~ Sex + Age + Eth, data = q, theta = 1.5)
  a <- anova(fit)
  expect_true(all(a$theta == 1.5))
  ref <- anova(glm(Days ~ Sex + Age + Eth, data = q,
                   family = MASS::negative.binomial(1.5)),
               test = "Chisq", dispersion = 1)
  expect_equal(a[["LR stat."]], ref$Deviance, tolerance = 1e-7)
  expect_equal(a[["Pr(>Chi)"]], ref[["Pr(>Chi)"]], tolerance = 1e-6)
  expect_match(attr(a, "heading")[3], "theta fixed at 1.5")
})

test_that("a term with no estimable coefficient has no test", {
  d <- nb_test_data()
  d$x2 <- 2 * d$x
  fit <- suppressWarnings(glmnb_fast(y ~ x + x2 + grp, data = d))
  a <- anova(fit)
  expect_equal(a$Df, c(NA, 1, 0, 1))
  expect_true(is.na(a[["Pr(>Chi)"]][3]))
  expect_equal(a[["LR stat."]][3], 0, tolerance = 1e-8)
})

test_that("several models are compared as by MASS", {
  q <- MASS::quine
  f1 <- glmnb_fast(Days ~ Sex, data = q)
  f2 <- glmnb_fast(Days ~ Sex + Age + Eth, data = q)
  f3 <- glmnb_fast(Days ~ Sex * Age + Eth + Lrn, data = q)
  a <- anova(f3, f1, f2)
  m <- anova(MASS::glm.nb(Days ~ Sex, data = q),
             MASS::glm.nb(Days ~ Sex + Age + Eth, data = q),
             MASS::glm.nb(Days ~ Sex * Age + Eth + Lrn, data = q))
  expect_s3_class(a, "anova")
  expect_equal(a$theta, m$theta, tolerance = 1e-6)
  expect_equal(a[["Resid. Df"]], m[["Resid. df"]])
  expect_equal(a[["2 x log-lik."]], m[["   2 x log-lik."]], tolerance = 1e-9)
  expect_equal(a$Df, m[["   df"]])
  expect_equal(a[["LR stat."]], m[["LR stat."]], tolerance = 1e-7)
  expect_equal(a[["Pr(>Chi)"]], m[["Pr(Chi)"]], tolerance = 1e-6)
  expect_match(attr(a, "heading")[2], "Model 1: Days ~ Sex\n", fixed = TRUE)
})

test_that("invalid comparisons are rejected", {
  q <- MASS::quine
  f1 <- glmnb_fast(Days ~ Sex, data = q)
  f2 <- glmnb_fast(Days ~ Sex + Age, data = q)
  expect_error(anova(f1, glm(Days ~ Sex, data = q, family = poisson)),
               "not all objects")
  q$Days2 <- q$Days + 1
  expect_error(anova(f1, glmnb_fast(Days2 ~ Sex, data = q)),
               "same response")
  expect_error(anova(f1, glmnb_fast(Days ~ Sex, data = q[-1, ])),
               "number of observations")
  expect_warning(anova(f1, f2, test = "F"), "only likelihood ratio")
})

test_that("the table prints", {
  fit <- glmnb_fast(Days ~ Sex + Age, data = MASS::quine)
  expect_output(print(anova(fit)), "Terms added sequentially")
  expect_output(print(anova(fit, glmnb_fast(Days ~ Sex,
                                            data = MASS::quine))),
                "Model 2: Days ~ Sex \\+ Age")
})
