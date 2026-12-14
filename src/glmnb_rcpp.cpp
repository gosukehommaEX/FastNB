// Interfaces between R and the core routines in nb_core.cpp.
#include <Rcpp.h>

#include <cmath>
#include <vector>

#include "nb_core.h"

using namespace Rcpp;

//' Fit the negative binomial regression model (compiled engine)
//'
//' Called by \code{glmnb_fast()} and \code{glmnb_fit_fast()}; not intended
//' to be called directly.
//'
//' @param X Numeric design matrix with full column rank.
//' @param y Numeric vector of non-negative responses.
//' @param offset Numeric vector of offsets on the log scale.
//' @param weights Numeric vector of non-negative prior weights.
//' @param start Numeric vector of starting coefficients, or \code{NULL}.
//' @param theta Starting value of theta, or its fixed value when
//'   \code{fix_theta} is \code{TRUE}; a non-positive value asks for the
//'   moment estimator.
//' @param fix_theta Logical; hold theta fixed.
//' @param epsilon Convergence tolerance.
//' @param maxit Largest number of iterations.
//' @param mode Form of the dispersion sums: 0 automatic, 1 tail, 2 distinct.
//' @return A list with the coefficients, their inverse expected information,
//'   the fitted means, theta, its standard error, the log-likelihood, the
//'   number of iterations and a status code.
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List glmnb_fit_cpp(NumericMatrix X, NumericVector y, NumericVector offset,
                   NumericVector weights, Nullable<NumericVector> start,
                   double theta, bool fix_theta, double epsilon, int maxit,
                   int mode) {
  const std::size_t n = X.nrow();
  const std::size_t p = X.ncol();
  fastnb::ResponseSummary rs;
  fastnb::summarize_response(y.begin(), weights.begin(), n, mode, rs);
  fastnb::FitControl ctl;
  ctl.epsilon = epsilon;
  ctl.maxit = maxit;
  fastnb::FitResult fit;
  std::vector<double> start_values;
  const double* start_ptr = nullptr;
  if (start.isNotNull()) {
    NumericVector s(start);
    start_values.assign(s.begin(), s.end());
    start_ptr = start_values.data();
  }
  fastnb::fit_nb(X.begin(), n, p, y.begin(), offset.begin(), weights.begin(),
                 rs, start_ptr, theta, fix_theta, ctl, fit);
  NumericMatrix cov(p, p);
  std::copy(fit.cov.begin(), fit.cov.end(), cov.begin());
  return List::create(
    Named("coefficients") = NumericVector(fit.beta.begin(), fit.beta.end()),
    Named("cov") = cov,
    Named("mu") = NumericVector(fit.mu.begin(), fit.mu.end()),
    Named("theta") = fit.theta,
    Named("se_theta") = fit.se_theta,
    Named("loglik") = fit.loglik,
    Named("iter") = fit.iter,
    Named("status") = fit.status,
    Named("tail") = rs.tail);
}

//' Two-group rate ratio fitted to many replications (compiled engine)
//'
//' Called by \code{nbcontrast_fast()}; not intended to be called directly.
//'
//' @param count Numeric matrix of counts, one row per replication.
//' @param exposure Numeric vector of exposures: a matrix of the same
//'   dimensions as \code{count} (when \code{exposure_matrix} is
//'   \code{TRUE}) or one value per column.
//' @param exposure_matrix Logical; whether \code{exposure} is a matrix.
//' @param treat Integer vector with 1 for the columns of the treatment group
//'   and 0 for those of the control group.
//' @param covar_fixed Numeric matrix with one row per column of
//'   \code{count} and one column per covariate that is the same in every
//'   replication (possibly no column).
//' @param covar_rows List of numeric matrices of the same dimensions as
//'   \code{count}, one per covariate that varies between replications.
//' @param theta Fixed value of theta when \code{fix_theta} is \code{TRUE}.
//' @param fix_theta Logical; hold theta fixed.
//' @param epsilon Convergence tolerance.
//' @param maxit Largest number of iterations.
//' @return A numeric matrix with one row per replication.
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericMatrix nbcontrast_cpp(NumericMatrix count, NumericVector exposure,
                             bool exposure_matrix, IntegerVector treat,
                             NumericMatrix covar_fixed, List covar_rows,
                             double theta, bool fix_theta, double epsilon,
                             int maxit) {
  const std::size_t nsim = count.nrow();
  const std::size_t n = count.ncol();
  const std::size_t q_fixed = covar_fixed.ncol();
  const std::size_t q_rows = covar_rows.size();
  const std::size_t p = 2 + q_fixed + q_rows;
  // Design matrix: the intercept, the treatment indicator, the covariates
  // that are the same in every replication, and the columns of the
  // covariates that vary between replications (filled in each row).
  std::vector<double> X(p * n);
  for (std::size_t i = 0; i < n; ++i) {
    X[i] = 1.0;
    X[n + i] = static_cast<double>(treat[i]);
  }
  for (std::size_t k = 0; k < q_fixed; ++k) {
    for (std::size_t i = 0; i < n; ++i) {
      X[(2 + k) * n + i] = covar_fixed(i, k);
    }
  }
  std::vector<const double*> z_rows(q_rows);
  for (std::size_t k = 0; k < q_rows; ++k) {
    NumericMatrix z = covar_rows[k];
    z_rows[k] = z.begin();
  }
  std::vector<double> y(n), offset(n), w(n, 1.0);
  fastnb::ResponseSummary rs;
  fastnb::FitControl ctl;
  ctl.epsilon = epsilon;
  ctl.maxit = maxit;
  fastnb::FitResult fit;
  NumericMatrix out(nsim, 9);
  for (std::size_t r = 0; r < nsim; ++r) {
    if (r % 1000 == 999) {
      Rcpp::checkUserInterrupt();
    }
    double events[2] = {0.0, 0.0};
    double time[2] = {0.0, 0.0};
    for (std::size_t i = 0; i < n; ++i) {
      y[i] = count(r, i);
      const double e = exposure_matrix ? exposure[r + nsim * i] : exposure[i];
      offset[i] = std::log(e);
      events[treat[i]] += y[i];
      time[treat[i]] += e;
    }
    for (std::size_t k = 0; k < q_rows; ++k) {
      double* col = X.data() + (2 + q_fixed + k) * n;
      for (std::size_t i = 0; i < n; ++i) {
        col[i] = z_rows[k][r + nsim * i];
      }
    }
    if (!(events[0] > 0.0) || !(events[1] > 0.0)) {
      // The maximum likelihood estimate of a rate is zero.
      for (int k = 0; k < 7; ++k) {
        out(r, k) = NA_REAL;
      }
      out(r, 7) = 0.0;
      out(r, 8) = 5.0;
      continue;
    }
    // Without covariates, the Poisson estimates of the two rates are the
    // starting values; with covariates, fit_nb() finds its own.
    double start[2];
    start[0] = std::log(events[0] / time[0]);
    start[1] = std::log(events[1] / time[1]) - start[0];
    fastnb::summarize_response(y.data(), w.data(), n, 0, rs);
    fastnb::fit_nb(X.data(), n, p, y.data(), offset.data(), w.data(), rs,
                   p == 2 ? start : nullptr, fix_theta ? theta : 0.0,
                   fix_theta, ctl, fit);
    if (fit.status == 2 || fit.status == 4) {
      for (int k = 0; k < 7; ++k) {
        out(r, k) = NA_REAL;
      }
    } else {
      out(r, 0) = fit.beta[1];
      out(r, 1) = std::sqrt(fit.cov[p + 1]);
      out(r, 2) = fit.beta[1] / out(r, 1);
      out(r, 3) = fit.theta;
      out(r, 4) = fit.se_theta;
      out(r, 5) = std::exp(fit.beta[0]);
      out(r, 6) = std::exp(fit.beta[0] + fit.beta[1]);
    }
    out(r, 7) = fit.iter;
    out(r, 8) = fit.status;
  }
  return out;
}
