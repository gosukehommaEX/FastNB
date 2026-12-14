// Core routines for the maximum likelihood fit of the negative binomial
// (NB2) regression model with a log link:
//   y_i ~ NB(mu_i, theta), var(y_i) = mu_i + mu_i^2 / theta,
//   log(mu_i) = x_i' beta + offset_i,
// with prior (case) weights w_i in the log-likelihood.
#ifndef FASTNB_NB_CORE_H
#define FASTNB_NB_CORE_H

#include <cstddef>
#include <vector>

namespace fastnb {

// Summary of the response that is fixed during the iteration. The terms of
// the log-likelihood that involve lgamma(y_i + theta), digamma(y_i + theta)
// and trigamma(y_i + theta) are evaluated from it.
//
// Tail form (integer responses): with W_j = sum of w_i over y_i > j,
//   sum_i w_i [lgamma(y_i + theta) - lgamma(theta)]   = sum_j W_j log(theta + j)
//   sum_i w_i [digamma(y_i + theta) - digamma(theta)] = sum_j W_j / (theta + j)
//   sum_i w_i [trigamma(y_i + theta) - trigamma(theta)]
//                                              = -sum_j W_j / (theta + j)^2,
// where j runs over 0, ..., max(y) - 1. No special function is evaluated.
//
// Distinct form (any non-negative responses): the special functions are
// evaluated once per distinct positive response value, with the summed
// weights of the observations that share it.
struct ResponseSummary {
  bool tail;
  std::vector<double> tail_weight;  // W_j, j = 0, ..., max(y) - 1
  std::vector<double> value;        // distinct positive responses
  std::vector<double> mass;         // summed weights of each distinct value
  double lgamma_y1;                 // sum_i w_i lgamma(y_i + 1)
  double weight_sum;                // sum_i w_i
};

// Builds the summary. mode = 0 chooses the cheaper form, 1 asks for the
// tail form (used only when every response is an integer of moderate size)
// and 2 asks for the distinct form.
void summarize_response(const double* y, const double* w, std::size_t n,
                        int mode, ResponseSummary& rs);

// Weighted sum of lgamma(y + theta) - lgamma(theta).
double dispersion_lgamma(const ResponseSummary& rs, double theta);

// Weighted sums of the digamma differences (dg) and of the trigamma
// differences (tg).
void dispersion_derivatives(const ResponseSummary& rs, double theta,
                            double& dg, double& tg);

struct FitControl {
  double epsilon;  // relative change of the log-likelihood
  int maxit;       // largest number of Newton iterations
};

struct FitResult {
  std::vector<double> beta;
  std::vector<double> cov;  // p x p inverse expected information (col-major)
  std::vector<double> mu;
  double theta;
  double se_theta;
  double loglik;
  int iter;
  // 0 converged, 1 iteration limit reached, 2 singular information matrix,
  // 3 the likelihood could not be increased along the Newton direction,
  // 4 non-finite starting values.
  int status;
};

// Fits the model. X is n x p in column-major order. start (length p) may be
// a null pointer, in which case the starting values come from a weighted
// least squares step of the Poisson model. theta0 > 0 gives the starting
// value (or the fixed value when fix_theta is true) of theta; otherwise the
// moment estimator of MASS::theta.ml() at the starting fit is used.
void fit_nb(const double* X, std::size_t n, std::size_t p, const double* y,
            const double* offset, const double* w, const ResponseSummary& rs,
            const double* start, double theta0, bool fix_theta,
            const FitControl& ctl, FitResult& out);

}  // namespace fastnb

#endif
