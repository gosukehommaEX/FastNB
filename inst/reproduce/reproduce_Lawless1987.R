# Reproduction of Lawless (1987), Example 2 (Ames salmonella assay), with
# glmnb_fast().
#
# Lawless, J. F. (1987). Negative binomial and mixed Poisson regression.
# The Canadian Journal of Statistics, 15(3), 209-225.
#
# Data: Table 5 of the article (number of revertant colonies at six doses of
# quinoline, three plates per dose), typed in below and checked against the
# printed table. Model: log mu = b0 + b1 x + b2 log(x + 10).
#
# Published values reproduced (Section 6, Example 2):
#   - maximum likelihood: alpha = 1 / theta, b0, b1, b2 and their standard
#     errors. Lawless reports standard errors from the observed information
#     of (b, alpha) evaluated at the estimates (his equations (2.5) and
#     (2.6)); they are recomputed below from the fit of glmnb_fast(). The
#     standard errors of vcov(), which use the expected information as
#     MASS::glm.nb() does, are also compared (EXPLAINED).
#   - moment estimation (Breslow 1984): alpha solves the Pearson equation
#     (2.10), b is the fit with theta fixed at 1 / alpha (glmnb_fast() with
#     the argument theta), and the standard errors of b are from the
#     observed information of b at the fixed alpha.
#   - the likelihood ratio statistic R for alpha = 0 (Poisson model).
# The standard error 0.0303 of the moment estimate of alpha comes from the
# asymptotic variance (3.4) of the moment estimator, which is not part of the
# package, and is not reproduced.
#
# Run from the package root (the folder of FastNB.Rproj) after
# devtools::load_all() or library(FastNB):
#   source("inst/reproduce/reproduce_Lawless1987.R")
# Writes inst/reproduce/results/reproduce_Lawless1987.csv.
#
# Verdicts
#   PASS       the value of the package rounds to the published value (it is
#              within half a unit of the last published digit) and agrees
#              with the same quantity from MASS within TOL_MASS.
#   EXPLAINED  the value differs from the published value by more than the
#              rounding but less than the tolerance of a reason registered in
#              inst/validation/explained.csv, and agrees with MASS within
#              TOL_MASS.
#   FAIL       any other case.
# Set TAMPER <- TRUE to perturb the values of the package by a relative 1e-3,
# or TAMPER_PUBLISHED <- TRUE to perturb the published values by a relative
# 5e-2, and confirm that the script reports FAIL.

if (!exists("TAMPER")) TAMPER <- FALSE
if (!exists("TAMPER_PUBLISHED")) TAMPER_PUBLISHED <- FALSE
TOL_MASS <- 1e-4
SCRIPT <- "reproduce_Lawless1987.R"
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"),
                             stringsAsFactors = FALSE)

ames <- data.frame(
  x = rep(c(0, 10, 33, 100, 333, 1000), each = 3),
  y = c(15, 21, 29, 16, 18, 21, 16, 26, 33, 27, 41, 60, 33, 38, 41,
        20, 27, 42))
model <- y ~ x + log(x + 10)

# Observed information of (b, theta) for the log link, as minus the second
# derivatives of the log-likelihood.
observed_information <- function(X, y, mu, theta) {
  a <- theta + mu
  i_bb <- crossprod(X, X * (theta * mu * (y + theta) / a^2))
  i_bt <- -colSums(X * (mu * (y - mu) / a^2))
  i_tt <- -sum(trigamma(y + theta) - trigamma(theta) + 1 / theta - 2 / a +
                 (y + theta) / a^2)
  rbind(cbind(i_bb, i_bt), c(i_bt, i_tt))
}

# Standard errors of (b, alpha) from the joint observed information.
se_joint <- function(fit) {
  X <- stats::model.matrix(fit)
  p <- ncol(X)
  v <- solve(observed_information(X, fit$y, stats::fitted(fit), fit$theta))
  unname(c(sqrt(diag(v))[seq_len(p)], sqrt(v[p + 1, p + 1]) / fit$theta^2))
}

# Standard errors of b from the observed information at a fixed theta.
se_fixed <- function(fit, theta) {
  X <- stats::model.matrix(fit)
  p <- ncol(X)
  i <- observed_information(X, fit$y, stats::fitted(fit), theta)
  unname(sqrt(diag(solve(i[seq_len(p), seq_len(p)]))))
}

# Moment estimate of alpha: root of the Pearson equation (2.10).
pearson_root <- function(fit_at) {
  n <- nrow(ames)
  g <- function(alpha) {
    fit <- fit_at(1 / alpha)
    mu <- stats::fitted(fit)
    sum((ames$y - mu)^2 / (mu * (1 + alpha * mu))) - (n - 3)
  }
  stats::uniroot(g, c(1e-3, 1), tol = 1e-12)$root
}

# Maximum likelihood.
fast <- glmnb_fast(model, data = ames)
mass <- MASS::glm.nb(model, data = ames)
poisson_ll <- as.numeric(stats::logLik(
  stats::glm(model, family = stats::poisson, data = ames)))

# Moment estimation.
a_fast <- pearson_root(function(th) glmnb_fast(model, data = ames, theta = th))
a_mass <- pearson_root(function(th) stats::glm(
  model, family = MASS::negative.binomial(th), data = ames))
fast_m <- glmnb_fast(model, data = ames, theta = 1 / a_fast)
mass_m <- stats::glm(model, family = MASS::negative.binomial(1 / a_mass),
                     data = ames)

rows <- list(
  list("ML: alpha", 0.0488, 4, 1 / fast$theta, 1 / mass$theta, NA),
  list("ML: SE(alpha), SE.theta / theta^2", 0.0275, 4,
       fast$SE.theta / fast$theta^2, mass$SE.theta / mass$theta^2, NA))
b_names <- c("b0", "b1", "b2")
b_pub <- c(2.198, -0.000980, 0.313)
b_dig <- c(3, 6, 3)
se_pub <- c(0.321, 0.000381, 0.0868)
se_dig <- c(3, 6, 4)
se_fast <- se_joint(fast)
se_mass <- se_joint(mass)
for (j in 1:3) {
  rows[[length(rows) + 1]] <- list(
    paste0("ML: ", b_names[j]), b_pub[j], b_dig[j],
    unname(stats::coef(fast)[j]), unname(stats::coef(mass)[j]), NA)
}
for (j in 1:3) {
  rows[[length(rows) + 1]] <- list(
    paste0("ML: SE(", b_names[j], "), observed information"), se_pub[j],
    se_dig[j], se_fast[j], se_mass[j], NA)
}
rows[[length(rows) + 1]] <- list(
  "ML: SE(alpha), observed information", 0.0275, 4, se_fast[4],
  se_mass[4], NA)
for (j in 1:3) {
  rows[[length(rows) + 1]] <- list(
    paste0("ML: SE(", b_names[j], "), vcov()"), se_pub[j], se_dig[j],
    sqrt(diag(stats::vcov(fast)))[[j]], sqrt(diag(stats::vcov(mass)))[[j]],
    "SE from vcov()")
}
rows[[length(rows) + 1]] <- list("Moment: alpha", 0.0718, 4, a_fast, a_mass,
                                 NA)
bm_pub <- c(2.203, -0.000974, 0.311)
sem_pub <- c(0.359, 0.000430, 0.0974)
sem_dig <- c(3, 6, 4)
sem_fast <- se_fixed(fast_m, 1 / a_fast)
sem_mass <- se_fixed(mass_m, 1 / a_mass)
for (j in 1:3) {
  rows[[length(rows) + 1]] <- list(
    paste0("Moment: ", b_names[j]), bm_pub[j], b_dig[j],
    unname(stats::coef(fast_m)[j]), unname(stats::coef(mass_m)[j]), NA)
}
for (j in 1:3) {
  rows[[length(rows) + 1]] <- list(
    paste0("Moment: SE(", b_names[j], "), observed information"),
    sem_pub[j], sem_dig[j], sem_fast[j], sem_mass[j], NA)
}
rows[[length(rows) + 1]] <- list(
  "Likelihood ratio statistic R for alpha = 0", 10.4, 1,
  fast$twologlik - 2 * poisson_ll, mass$twologlik - 2 * poisson_ll,
  "LR statistic")

# Tolerance of each registered reason (absolute or relative to the published
# value), as stated in inst/validation/explained.csv.
explained_tolerance <- function(key, published) {
  switch(key,
         "SE from vcov()" = 0.02 * abs(published),
         "LR statistic" = 0.1)
}

res <- do.call(rbind, lapply(rows, function(r) {
  data.frame(item = r[[1]], published = r[[2]], digits = r[[3]],
             FastNB = r[[4]], MASS = r[[5]], reason = r[[6]],
             stringsAsFactors = FALSE)
}))
if (TAMPER) res$FastNB <- res$FastNB * (1 + 1e-3)
if (TAMPER_PUBLISHED) res$published <- res$published * (1 + 5e-2)
res$difference <- res$FastNB - res$published
res$verdict <- vapply(seq_len(nrow(res)), function(i) {
  r <- res[i, ]
  agree_mass <- abs(r$FastNB - r$MASS) <= TOL_MASS * abs(r$MASS) + 1e-12
  if (!agree_mass) return("FAIL")
  if (abs(r$difference) <= 0.5 * 10^(-r$digits) + 1e-12) return("PASS")
  if (!is.na(r$reason)) {
    registered <- any(explained$script == SCRIPT & explained$item == r$reason)
    if (registered &&
        abs(r$difference) <= explained_tolerance(r$reason, r$published)) {
      return("EXPLAINED")
    }
  }
  "FAIL"
}, character(1))
res$reason[res$verdict != "EXPLAINED"] <- NA
res <- res[, c("item", "published", "digits", "FastNB", "MASS", "difference",
               "verdict", "reason")]

utils::write.csv(res, file.path(out_dir, "reproduce_Lawless1987.csv"),
                 row.names = FALSE)
print(res, digits = 6)
print(table(factor(res$verdict,
                   levels = c("PASS", "EXPLAINED", "FAIL", "INFO"))))
