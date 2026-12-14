# Reproduction of Deb and Trivedi (1997), Table IV, NB2 class, model NB
# (AIC and BIC of the six measures of utilization), with glmnb_fast().
#
# Deb, P. and Trivedi, P. K. (1997). Demand for medical care by the elderly:
# a finite mixture approach. Journal of Applied Econometrics, 12(3),
# 313-336.
#
# Data: NMES1988 in the package 'AER' (National Medical Expenditure Survey
# 1987-88, 4406 individuals aged 66 and over). The measures of utilization of
# the article and the responses of the data:
#   OFP visits, OFNP nvisits, OPP ovisits, OPNP novisits, EMR emergency,
#   HOSP hospital.
# The regressors of Table I of the article: EXCLHLTH and POORHLTH (health,
# reference "average"), NUMCHRON (chronic), ADLDIFF (adl), NOREAST, MIDWEST
# and WEST (region, reference "other"), AGE (age), BLACK (afam), MALE
# (gender), MARRIED (married), SCHOOL (school), FAMINC (income), EMPLOYED
# (employed), PRIVINS (insurance) and MEDICAID (medicaid); with the intercept
# and theta, 18 parameters as in Table II of the article.
#
# The article defines AIC = -2 log L + 2K and BIC = -2 log L + K log N; they
# are computed with stats::AIC() and stats::BIC() on the fits of
# glmnb_fast() and of MASS::glm.nb().
#
# Run from the package root (the folder of FastNB.Rproj) after
# devtools::load_all() or library(FastNB):
#   source("inst/reproduce/reproduce_DebTrivedi1997.R")
# Writes inst/reproduce/results/reproduce_DebTrivedi1997.csv.
#
# Verdicts
#   PASS       the value of the package rounds to the published value (the
#              published values are integers) and agrees with MASS::glm.nb()
#              within TOL_MASS.
#   FAIL       any other case.
# Set TAMPER <- TRUE to perturb the values of the package by a relative 1e-3,
# or TAMPER_PUBLISHED <- TRUE to perturb the published values by a relative
# 5e-2, and confirm that the script reports FAIL.

if (!requireNamespace("AER", quietly = TRUE)) {
  stop("The data NMES1988 are in the package 'AER': ",
       "install.packages(\"AER\")", call. = FALSE)
}
if (!exists("TAMPER")) TAMPER <- FALSE
if (!exists("TAMPER_PUBLISHED")) TAMPER_PUBLISHED <- FALSE
TOL_MASS <- 1e-6
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

nmes_env <- new.env()
utils::data("NMES1988", package = "AER", envir = nmes_env)
nmes <- nmes_env$NMES1988
nmes$health <- stats::relevel(nmes$health, ref = "average")
nmes$region <- stats::relevel(nmes$region, ref = "other")

regressors <- paste("health + chronic + adl + region + age + afam + gender +",
                    "married + school + income + employed + insurance +",
                    "medicaid")
published <- data.frame(
  measure = c("OFP", "OFNP", "OPP", "OPNP", "EMR", "HOSP"),
  response = c("visits", "nvisits", "ovisits", "novisits", "emergency",
               "hospital"),
  AIC = c(24440, 11900, 8229, 6245, 5360, 5729),
  BIC = c(24555, 12015, 8344, 6360, 5475, 5844),
  stringsAsFactors = FALSE)

res <- do.call(rbind, lapply(seq_len(nrow(published)), function(i) {
  model <- stats::as.formula(paste(published$response[i], "~", regressors))
  fast <- glmnb_fast(model, data = nmes)
  mass <- MASS::glm.nb(model, data = nmes)
  stopifnot(length(stats::coef(fast)) + 1 == 18)
  data.frame(item = paste(published$measure[i], c("AIC", "BIC")),
             published = c(published$AIC[i], published$BIC[i]), digits = 0,
             FastNB = c(stats::AIC(fast), stats::BIC(fast)),
             MASS = c(stats::AIC(mass), stats::BIC(mass)),
             stringsAsFactors = FALSE)
}))
if (TAMPER) res$FastNB <- res$FastNB * (1 + 1e-3)
if (TAMPER_PUBLISHED) res$published <- res$published * (1 + 5e-2)
res$difference <- res$FastNB - res$published
res$verdict <- ifelse(
  abs(res$FastNB - res$MASS) <= TOL_MASS * abs(res$MASS) &
    abs(res$difference) <= 0.5 * 10^(-res$digits) + 1e-12, "PASS", "FAIL")

utils::write.csv(res, file.path(out_dir, "reproduce_DebTrivedi1997.csv"),
                 row.names = FALSE)
print(res, digits = 8)
print(table(factor(res$verdict,
                   levels = c("PASS", "EXPLAINED", "FAIL", "INFO"))))
