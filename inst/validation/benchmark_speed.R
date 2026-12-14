# Computing times of MASS::glm.nb() and of the functions of FastNB.
#
# Run from the package root (the folder of FastNB.Rproj) after
# devtools::install() and library(FastNB) (devtools::load_all() compiles the
# C++ code without optimization, which makes the times too long):
#   source("inst/validation/benchmark_speed.R")
# Writes inst/validation/results/benchmark_speed.csv (verdict INFO: times
# depend on the computer) and benchmark_speed_session.txt.

SEED <- 20261213L
out_dir <- file.path("inst", "validation", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

time_per_call <- function(expr, reps, env = parent.frame()) {
  expr <- substitute(expr)
  eval(expr, env)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) eval(expr, env)
  (proc.time()[["elapsed"]] - t0) / reps * 1000
}

set.seed(SEED)
rows <- list()
for (n in c(100L, 1000L, 10000L)) {
  d <- data.frame(x = stats::rnorm(n),
                  g = factor(sample(letters[1:4], n, TRUE)),
                  e = stats::runif(n, 0.5, 2))
  d$y <- stats::rnbinom(n, size = 1,
                        mu = d$e * exp(0.5 + 0.3 * d$x + 0.2 * (d$g == "b")))
  X <- stats::model.matrix(~ x + g, d)
  reps <- if (n <= 1000L) 100L else 10L
  t_mass <- time_per_call(
    MASS::glm.nb(y ~ x + g + offset(log(e)), data = d), reps)
  t_fast <- time_per_call(
    glmnb_fast(y ~ x + g + offset(log(e)), data = d), reps)
  t_fit <- time_per_call(glmnb_fit_fast(X, d$y, offset = log(d$e)), reps)
  rows[[length(rows) + 1L]] <- data.frame(
    task = "one regression fit (5 coefficients)", n = n, trials = 1L,
    method = c("MASS::glm.nb", "glmnb_fast", "glmnb_fit_fast"),
    milliseconds = c(t_mass, t_fast, t_fit),
    speedup = t_mass / c(t_mass, t_fast, t_fit), verdict = "INFO")
}

nsim <- 200L
n <- 100L
group <- rep(c("C", "T"), each = n / 2)
exposure <- matrix(stats::runif(nsim * n, 0.5, 1.5), nsim, n)
count <- matrix(stats::rnbinom(nsim * n, size = 1,
                               mu = exposure * rep(ifelse(group == "C", 1.2,
                                                          0.8), each = nsim)),
                nsim, n)
loop_mass <- function() {
  for (r in seq_len(nsim)) {
    d <- data.frame(y = count[r, ], e = exposure[r, ],
                    g = factor(group, levels = c("C", "T")))
    suppressWarnings(MASS::glm.nb(y ~ g + offset(log(e)), data = d))
  }
}
t_loop <- time_per_call(loop_mass(), 1L)
t_batch <- time_per_call(nbcontrast_fast(count, exposure, group), 5L)
rows[[length(rows) + 1L]] <- data.frame(
  task = "two-group rate ratio in simulated trials", n = n, trials = nsim,
  method = c("MASS::glm.nb in a loop", "nbcontrast_fast"),
  milliseconds = c(t_loop, t_batch), speedup = t_loop / c(t_loop, t_batch),
  verdict = "INFO")

results <- do.call(rbind, rows)
utils::write.csv(results, file.path(out_dir, "benchmark_speed.csv"),
                 row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()),
           file.path(out_dir, "benchmark_speed_session.txt"))
print(results)
