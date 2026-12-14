# Reproduction of Cameron and Trivedi (1986), Table III, column (4)
# (Negbin II), with glmnb_fast().
#
# Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on count
# data: comparisons and applications of some estimators and tests. Journal
# of Applied Econometrics, 1(1), 29-53.
#
# Data: DoctorVisits in the package 'AER' (Australian Health Survey 1977-78,
# 5190 adults; the response NOCNSLT of the article is 'visits'). The Negbin
# II model of the article is the NB2 model of glmnb_fast() with
# alpha = 1 / theta. Row labels of the article and the terms of the model:
#   One (Intercept), SEX genderfemale, AGE age, AGESQ I(age^2),
#   INCOME income, LEVYPLUS privateyes, FREEPOOR freepooryes,
#   FREEREPAT freerepatyes, ILLNESS illness, ACTDAYS reduced, HSCORE health,
#   CHCOND1 nchronicyes, CHCOND2 lchronicyes.
#
# Published values reproduced: the 13 coefficients, alpha, their standard
# errors and -log L. The standard errors of the article are the BHHH
# standard errors (inverse of the outer product of the score vectors of
# (b, alpha)); they are recomputed below from the fit of glmnb_fast().
#
# Run from the package root (the folder of FastNB.Rproj) after
# devtools::load_all() or library(FastNB):
#   source("inst/reproduce/reproduce_CameronTrivedi1986.R")
# Writes inst/reproduce/results/reproduce_CameronTrivedi1986.csv.
#
# Verdicts
#   PASS       the value of the package rounds to the published value (it is
#              within half a unit of the last published digit) and agrees
#              with the same quantity from MASS::glm.nb() within TOL_MASS.
#   EXPLAINED  the value differs from the published value by more than the
#              rounding but less than the tolerance of a reason registered in
#              inst/validation/explained.csv, and agrees with MASS within
#              TOL_MASS.
#   FAIL       any other case.
#   INFO       -log L evaluated at the published estimates, shown as evidence
#              for the EXPLAINED rows.
# Set TAMPER <- TRUE to perturb the values of the package by a relative 1e-3,
# or TAMPER_PUBLISHED <- TRUE to perturb the published values by a relative
# 5e-2, and confirm that the script reports FAIL.

if (!requireNamespace("AER", quietly = TRUE)) {
  stop("The data DoctorVisits are in the package 'AER': ",
       "install.packages(\"AER\")", call. = FALSE)
}
if (!exists("TAMPER")) TAMPER <- FALSE
if (!exists("TAMPER_PUBLISHED")) TAMPER_PUBLISHED <- FALSE
TOL_MASS <- 1e-4
SCRIPT <- "reproduce_CameronTrivedi1986.R"
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
explained <- utils::read.csv(file.path("inst", "validation", "explained.csv"),
                             stringsAsFactors = FALSE)

dv_env <- new.env()
utils::data("DoctorVisits", package = "AER", envir = dv_env)
dv <- dv_env$DoctorVisits
model <- visits ~ gender + age + I(age^2) + income + private + freepoor +
  freerepat + illness + reduced + health + nchronic + lchronic

published <- data.frame(
  label = c("One", "SEX", "AGE", "AGESQ", "INCOME", "LEVYPLUS", "FREEPOOR",
            "FREEREPAT", "ILLNESS", "ACTDAYS", "HSCORE", "CHCOND1",
            "CHCOND2"),
  term = c("(Intercept)", "genderfemale", "age", "I(age^2)", "income",
           "privateyes", "freepooryes", "freerepatyes", "illness", "reduced",
           "health", "nchronicyes", "lchronicyes"),
  estimate = c(-2.1902, 0.2164, -0.2207, 0.6137, -0.1422, 0.1191, -0.4978,
               0.1458, 0.2145, 0.1437, 0.0381, 0.0997, 0.1905),
  se = c(0.2224, 0.0659, 1.2334, 1.3801, 0.0976, 0.0849, 0.1750, 0.1174,
         0.0257, 0.0075, 0.0143, 0.0766, 0.0948),
  stringsAsFactors = FALSE)
alpha_pub <- 1.0766
alpha_se_pub <- 0.0984
nll_pub <- 3198.744

# BHHH standard errors of (b, alpha): inverse of the sum of the outer
# products of the score vectors of each observation.
bhhh_se <- function(X, y, mu, theta) {
  s_b <- X * (theta * (y - mu) / (theta + mu))
  s_theta <- digamma(y + theta) - digamma(theta) + log(theta) + 1 -
    log(theta + mu) - (theta + y) / (theta + mu)
  s <- cbind(s_b, -theta^2 * s_theta)
  unname(sqrt(diag(solve(crossprod(s)))))
}

fast <- glmnb_fast(model, data = dv)
mass <- MASS::glm.nb(model, data = dv)
stopifnot(identical(names(stats::coef(fast)), published$term))
X <- stats::model.matrix(fast)
y <- dv$visits
se_fast <- bhhh_se(X, y, stats::fitted(fast), fast$theta)
se_mass <- bhhh_se(stats::model.matrix(mass), mass$y, stats::fitted(mass),
                   mass$theta)
mu_pub <- exp(drop(X %*% published$estimate))
nll_at_pub <- -sum(stats::dnbinom(y, size = 1 / alpha_pub, mu = mu_pub,
                                  log = TRUE))

res <- rbind(
  data.frame(item = published$label, published = published$estimate,
             digits = 4, FastNB = unname(stats::coef(fast)),
             MASS = unname(stats::coef(mass)), reason = "coefficients",
             tolerance = 0.02 * published$se, stringsAsFactors = FALSE),
  data.frame(item = "alpha", published = alpha_pub, digits = 4,
             FastNB = 1 / fast$theta, MASS = 1 / mass$theta,
             reason = "coefficients", tolerance = 0.02 * alpha_se_pub,
             stringsAsFactors = FALSE),
  data.frame(item = paste0("SE(", c(published$label, "alpha"), "), BHHH"),
             published = c(published$se, alpha_se_pub), digits = 4,
             FastNB = se_fast, MASS = se_mass, reason = "BHHH SE",
             tolerance = 0.01 * c(published$se, alpha_se_pub),
             stringsAsFactors = FALSE),
  data.frame(item = "-log L", published = nll_pub, digits = 3,
             FastNB = -fast$twologlik / 2, MASS = -mass$twologlik / 2,
             reason = NA, tolerance = NA, stringsAsFactors = FALSE),
  data.frame(item = "-log L at the published estimates", published = nll_pub,
             digits = 3, FastNB = nll_at_pub, MASS = NA, reason = NA,
             tolerance = NA, stringsAsFactors = FALSE))
info <- res$item == "-log L at the published estimates"
if (TAMPER) res$FastNB[!info] <- res$FastNB[!info] * (1 + 1e-3)
if (TAMPER_PUBLISHED) res$published <- res$published * (1 + 5e-2)
res$difference <- res$FastNB - res$published
res$verdict <- vapply(seq_len(nrow(res)), function(i) {
  r <- res[i, ]
  if (info[i]) return("INFO")
  agree_mass <- abs(r$FastNB - r$MASS) <= TOL_MASS * abs(r$MASS) + 1e-12
  if (!agree_mass) return("FAIL")
  if (abs(r$difference) <= 0.5 * 10^(-r$digits) + 1e-12) return("PASS")
  if (!is.na(r$reason)) {
    registered <- any(explained$script == SCRIPT & explained$item == r$reason)
    if (registered && abs(r$difference) <= r$tolerance) return("EXPLAINED")
  }
  "FAIL"
}, character(1))
res$reason[res$verdict != "EXPLAINED"] <- NA
res <- res[, c("item", "published", "digits", "FastNB", "MASS", "difference",
               "tolerance", "verdict", "reason")]

utils::write.csv(res, file.path(out_dir, "reproduce_CameronTrivedi1986.csv"),
                 row.names = FALSE)
print(res, digits = 6)
print(table(factor(res$verdict,
                   levels = c("PASS", "EXPLAINED", "FAIL", "INFO"))))
