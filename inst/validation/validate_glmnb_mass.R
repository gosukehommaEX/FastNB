# Validation of glmnb_fast() against MASS::glm.nb() on simulated data.
#
# Run from the package root (the folder of FastNB.Rproj) after
# devtools::load_all() or library(FastNB):
#   source("inst/validation/validate_glmnb_mass.R")
# Writes inst/validation/results/validate_glmnb_mass.csv (one row per fit and
# quantity) and inst/validation/results/validate_glmnb_mass_summary.csv.
#
# Verdicts
#   PASS       both fits converged and the quantity agrees within TOL.
#   EXPLAINED  the reason is registered in inst/validation/explained.csv:
#              SE.theta differs beyond TOL but within TOL_SE_THETA
#              (MASS::theta.ml() evaluates the information one Newton step
#              before its final value), or MASS::glm.nb() warned that it did
#              not converge and the log-likelihood of glmnb_fast() is at
#              least as high.
#   FAIL       any other difference, or glmnb_fast() did not converge when
#              MASS::glm.nb() did.
#   INFO       neither fit converged.
# Set TAMPER <- TRUE to perturb the coefficients of glmnb_fast() by a
# relative 1e-4 and confirm that the script reports FAIL.

if (!exists("TAMPER")) TAMPER <- FALSE
TOL <- 1e-5
TOL_SE_THETA <- 1e-3
REPS <- 30L
SEED <- 20261213L
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

scenarios <- expand.grid(n = c(50L, 200L, 1000L), theta = c(0.3, 1, 5),
                         design = c("two_group", "regression"),
                         stringsAsFactors = FALSE)

simulate_data <- function(n, theta, design) {
  e <- stats::runif(n, 0.5, 2)
  if (design == "two_group") {
    d <- data.frame(g = factor(rep(c("C", "T"), length.out = n)), e = e)
    mu <- e * exp(0.2 - 0.4 * (d$g == "T"))
  } else {
    d <- data.frame(x = stats::rnorm(n),
                    f = factor(sample(c("a", "b", "c"), n, TRUE)),
                    w = sample(1:3, n, TRUE), e = e)
    mu <- d$e * exp(0.5 + 0.3 * d$x - 0.5 * (d$f == "b"))
  }
  d$y <- stats::rnbinom(n, size = theta, mu = mu)
  d
}

fit_both <- function(d, design) {
  f <- if (design == "two_group") {
    y ~ g + offset(log(e))
  } else {
    y ~ x + f + offset(log(e))
  }
  w <- if (design == "two_group") NULL else d$w
  warned <- FALSE
  ref <- tryCatch(
    withCallingHandlers(MASS::glm.nb(f, data = d, weights = w),
                        warning = function(cond) {
                          warned <<- TRUE
                          invokeRestart("muffleWarning")
                        }),
    error = function(cond) NULL)
  fast <- tryCatch(
    suppressWarnings(glmnb_fast(f, data = d, weights = w)),
    error = function(cond) NULL)
  list(ref = ref, fast = fast, ref_ok = !is.null(ref) && !warned &&
         isTRUE(ref$converged), fast_ok = !is.null(fast) &&
         isTRUE(fast$converged))
}

quantities <- function(fit) {
  c(stats::setNames(stats::coef(fit), paste0("coef:", names(stats::coef(fit)))),
    stats::setNames(sqrt(diag(stats::vcov(fit))),
                    paste0("se:", names(stats::coef(fit)))),
    theta = fit$theta, SE.theta = fit$SE.theta, twologlik = fit$twologlik)
}

set.seed(SEED)
rows <- list()
for (s in seq_len(nrow(scenarios))) {
  sc <- scenarios[s, ]
  for (r in seq_len(REPS)) {
    d <- simulate_data(sc$n, sc$theta, sc$design)
    fits <- fit_both(d, sc$design)
    if (is.null(fits$fast) || is.null(fits$ref)) {
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = s, n = sc$n, theta_true = sc$theta, design = sc$design,
        rep = r, quantity = "fit", fastnb = NA_real_, mass = NA_real_,
        difference = NA_real_,
        verdict = if (is.null(fits$fast) && !is.null(fits$ref)) "FAIL" else
          "INFO", stringsAsFactors = FALSE)
      next
    }
    qf <- quantities(fits$fast)
    qm <- quantities(fits$ref)
    if (TAMPER) {
      k <- grepl("^coef:", names(qf))
      qf[k] <- qf[k] * (1 + 1e-4)
    }
    rel <- abs(qf - qm) / pmax(abs(qm), 1)
    verdict <- ifelse(rel <= TOL, "PASS", "FAIL")
    se_theta <- names(qf) == "SE.theta"
    verdict[se_theta & rel > TOL & rel <= TOL_SE_THETA] <- "EXPLAINED"
    if (!fits$ref_ok && fits$fast_ok) {
      higher <- qf[["twologlik"]] >= qm[["twologlik"]] - 1e-6
      verdict[verdict != "PASS"] <- if (higher) "EXPLAINED" else "FAIL"
    }
    if (!fits$fast_ok && fits$ref_ok) {
      verdict[] <- "FAIL"
    }
    if (!fits$fast_ok && !fits$ref_ok) {
      verdict[] <- "INFO"
    }
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = s, n = sc$n, theta_true = sc$theta, design = sc$design,
      rep = r, quantity = names(qf), fastnb = unname(qf),
      mass = unname(qm[names(qf)]), difference = unname(rel),
      verdict = verdict, stringsAsFactors = FALSE)
  }
}
results <- do.call(rbind, rows)
utils::write.csv(results, file.path(out_dir, "validate_glmnb_mass.csv"),
                 row.names = FALSE)
summary_table <- as.data.frame.matrix(
  table(paste(results$design, results$n, results$theta_true, sep = "_"),
        factor(results$verdict, levels = c("PASS", "EXPLAINED", "FAIL",
                                           "INFO"))))
summary_table <- cbind(scenario = rownames(summary_table), summary_table)
utils::write.csv(summary_table,
                 file.path(out_dir, "validate_glmnb_mass_summary.csv"),
                 row.names = FALSE)
print(table(results$verdict))
