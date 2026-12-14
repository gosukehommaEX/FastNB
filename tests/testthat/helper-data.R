# Small data set used by several test files. The expected values of the
# fits were computed independently in Python (scipy.optimize and
# scipy.special); the script is kept outside the package, in
# Rpackage/python/expected_values.py of the project folder.
nb_test_data <- function() {
  data.frame(
    y = c(0, 2, 1, 5, 0, 3, 7, 1, 0, 4, 2, 9, 0, 1, 3, 6, 2, 0, 11, 4, 1, 0,
          2, 8, 3, 5, 0, 1, 4, 2),
    x = round(seq(-1.5, 1.4, by = 0.1), 1),
    grp = rep(0:1, 15),
    expo = rep(c(1, 0.5, 2), 10),
    wts = rep(c(1, 2, 0, 1, 3), 6)
  )
}

# Simulated two-group trials for the batch routine.
nb_test_trials <- function(nsim = 40L, n = 60L, seed = 11L) {
  set.seed(seed)
  group <- rep(c("C", "T"), each = n / 2)
  exposure <- matrix(stats::runif(nsim * n, 0.5, 1.5), nsim, n)
  mu <- exposure * rep(ifelse(group == "C", 1.4, 0.9), each = nsim)
  count <- matrix(stats::rnbinom(nsim * n, size = 1.2, mu = mu), nsim, n)
  list(count = count, exposure = exposure, group = group)
}
