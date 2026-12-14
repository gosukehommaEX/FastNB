// Maximum likelihood fit of the negative binomial (NB2) regression model.
// See nb_core.h for the model and the summary of the response.
#include "nb_core.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace fastnb {

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();
const int kPoissonSteps = 3;

// In-place Cholesky factorization A = L L' of a q x q symmetric matrix in
// column-major order (the lower triangle is used and overwritten by L).
// Returns false when A is not numerically positive definite.
bool cholesky(std::vector<double>& A, std::size_t q) {
  for (std::size_t j = 0; j < q; ++j) {
    double d = A[j + q * j];
    for (std::size_t k = 0; k < j; ++k) {
      d -= A[j + q * k] * A[j + q * k];
    }
    if (!(d > 0.0) || !std::isfinite(d)) {
      return false;
    }
    double ljj = std::sqrt(d);
    A[j + q * j] = ljj;
    for (std::size_t i = j + 1; i < q; ++i) {
      double s = A[i + q * j];
      for (std::size_t k = 0; k < j; ++k) {
        s -= A[i + q * k] * A[j + q * k];
      }
      A[i + q * j] = s / ljj;
    }
  }
  return true;
}

// Solves L L' x = b in place of b, given the Cholesky factor L.
void chol_solve(const std::vector<double>& L, std::size_t q,
                std::vector<double>& b) {
  for (std::size_t i = 0; i < q; ++i) {
    double s = b[i];
    for (std::size_t k = 0; k < i; ++k) {
      s -= L[i + q * k] * b[k];
    }
    b[i] = s / L[i + q * i];
  }
  for (std::size_t ii = q; ii-- > 0;) {
    double s = b[ii];
    for (std::size_t k = ii + 1; k < q; ++k) {
      s -= L[k + q * ii] * b[k];
    }
    b[ii] = s / L[ii + q * ii];
  }
}

// Inverse of A = L L' from its Cholesky factor, as a full q x q matrix.
void chol_inverse(const std::vector<double>& L, std::size_t q,
                  std::vector<double>& inv) {
  inv.assign(q * q, 0.0);
  std::vector<double> e(q);
  for (std::size_t j = 0; j < q; ++j) {
    std::fill(e.begin(), e.end(), 0.0);
    e[j] = 1.0;
    chol_solve(L, q, e);
    for (std::size_t i = 0; i < q; ++i) {
      inv[i + q * j] = e[i];
    }
  }
}

// Weighted cross-product X' diag(h) X (p x p, full) in column-major order.
void weighted_crossprod(const double* X, std::size_t n, std::size_t p,
                        const std::vector<double>& h,
                        std::vector<double>& out, std::size_t ld) {
  std::vector<double> v(n);
  for (std::size_t j = 0; j < p; ++j) {
    const double* xj = X + n * j;
    for (std::size_t i = 0; i < n; ++i) {
      v[i] = h[i] * xj[i];
    }
    for (std::size_t k = j; k < p; ++k) {
      const double* xk = X + n * k;
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s += v[i] * xk[i];
      }
      out[k + ld * j] = s;
      out[j + ld * k] = s;
    }
  }
}

// eta = X beta + offset.
void linear_predictor(const double* X, std::size_t n, std::size_t p,
                      const std::vector<double>& beta, const double* offset,
                      std::vector<double>& eta) {
  for (std::size_t i = 0; i < n; ++i) {
    eta[i] = offset[i];
  }
  for (std::size_t j = 0; j < p; ++j) {
    const double b = beta[j];
    const double* xj = X + n * j;
    for (std::size_t i = 0; i < n; ++i) {
      eta[i] += xj[i] * b;
    }
  }
}

// Log-likelihood at the linear predictor eta and the dispersion theta. The
// means mu = exp(eta) and lp = log1p(mu / theta) are stored for the next
// derivatives. The terms are written so that they stay accurate when theta
// is large:
//   y log(mu) + theta log(theta) - (y + theta) log(theta + mu)
//     = y (eta - log(theta) - lp) - theta lp.
// Returns NaN when a mean is zero or not finite.
double evaluate(const double* y, const double* w, std::size_t n,
                const std::vector<double>& eta, double theta,
                const ResponseSummary& rs, std::vector<double>& mu,
                std::vector<double>& lp) {
  const double log_theta = std::log(theta);
  double s = dispersion_lgamma(rs, theta) - rs.lgamma_y1;
  for (std::size_t i = 0; i < n; ++i) {
    const double m = std::exp(eta[i]);
    if (!(m > 0.0) || !std::isfinite(m)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double l = std::log1p(m / theta);
    mu[i] = m;
    lp[i] = l;
    if (w[i] != 0.0) {
      double term = -theta * l;
      if (y[i] > 0.0) {
        term += y[i] * (eta[i] - log_theta - l);
      }
      s += w[i] * term;
    }
  }
  return s;
}

}  // namespace

void summarize_response(const double* y, const double* w, std::size_t n,
                        int mode, ResponseSummary& rs) {
  rs.tail_weight.clear();
  rs.value.clear();
  rs.mass.clear();
  rs.lgamma_y1 = 0.0;
  rs.weight_sum = 0.0;
  bool integer = true;
  double ymax = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    rs.weight_sum += w[i];
    if (w[i] == 0.0) {
      continue;
    }
    rs.lgamma_y1 += w[i] * std::lgamma(y[i] + 1.0);
    if (y[i] != std::floor(y[i])) {
      integer = false;
    }
    if (y[i] > ymax) {
      ymax = y[i];
    }
  }
  // Counting array of the integer responses, used by both forms when it is
  // of moderate size.
  const double count_limit = 10.0 * static_cast<double>(n) + 1000.0;
  if (integer && ymax <= count_limit) {
    const std::size_t m = static_cast<std::size_t>(ymax);
    std::vector<double> freq(m + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      if (w[i] != 0.0) {
        freq[static_cast<std::size_t>(y[i])] += w[i];
      }
    }
    std::size_t distinct = 0;
    for (std::size_t k = 1; k <= m; ++k) {
      if (freq[k] != 0.0) {
        ++distinct;
      }
    }
    // One term of the tail form costs a logarithm and two divisions; one
    // term of the distinct form costs three special functions.
    bool use_tail = (mode == 1) || (mode == 0 && m <= 8 * distinct + 16);
    if (mode == 2) {
      use_tail = false;
    }
    rs.tail = use_tail;
    if (use_tail) {
      rs.tail_weight.assign(m, 0.0);
      double above = 0.0;
      for (std::size_t j = m; j-- > 0;) {
        above += freq[j + 1];
        rs.tail_weight[j] = above;
      }
    } else {
      rs.value.reserve(distinct);
      rs.mass.reserve(distinct);
      for (std::size_t k = 1; k <= m; ++k) {
        if (freq[k] != 0.0) {
          rs.value.push_back(static_cast<double>(k));
          rs.mass.push_back(freq[k]);
        }
      }
    }
    return;
  }
  // Non-integer or very large responses: distinct values by sorting.
  rs.tail = false;
  std::vector<std::pair<double, double> > pairs;
  pairs.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (w[i] != 0.0 && y[i] > 0.0) {
      pairs.push_back(std::make_pair(y[i], w[i]));
    }
  }
  std::sort(pairs.begin(), pairs.end());
  for (std::size_t k = 0; k < pairs.size(); ++k) {
    if (rs.value.empty() || pairs[k].first != rs.value.back()) {
      rs.value.push_back(pairs[k].first);
      rs.mass.push_back(pairs[k].second);
    } else {
      rs.mass.back() += pairs[k].second;
    }
  }
}

double dispersion_lgamma(const ResponseSummary& rs, double theta) {
  double lg = 0.0;
  if (rs.tail) {
    const std::size_t m = rs.tail_weight.size();
    for (std::size_t j = 0; j < m; ++j) {
      lg += rs.tail_weight[j] * std::log(theta + static_cast<double>(j));
    }
    return lg;
  }
  const double lg0 = std::lgamma(theta);
  for (std::size_t k = 0; k < rs.value.size(); ++k) {
    lg += rs.mass[k] * (std::lgamma(theta + rs.value[k]) - lg0);
  }
  return lg;
}

void dispersion_derivatives(const ResponseSummary& rs, double theta,
                            double& dg, double& tg) {
  dg = 0.0;
  tg = 0.0;
  if (rs.tail) {
    const std::size_t m = rs.tail_weight.size();
    for (std::size_t j = 0; j < m; ++j) {
      const double r = rs.tail_weight[j] / (theta + static_cast<double>(j));
      dg += r;
      tg -= r / (theta + static_cast<double>(j));
    }
    return;
  }
  const double dg0 = R::digamma(theta);
  const double tg0 = R::trigamma(theta);
  for (std::size_t k = 0; k < rs.value.size(); ++k) {
    const double a = theta + rs.value[k];
    dg += rs.mass[k] * (R::digamma(a) - dg0);
    tg += rs.mass[k] * (R::trigamma(a) - tg0);
  }
}

void fit_nb(const double* X, std::size_t n, std::size_t p, const double* y,
            const double* offset, const double* w, const ResponseSummary& rs,
            const double* start, double theta0, bool fix_theta,
            const FitControl& ctl, FitResult& out) {
  out.beta.assign(p, kNaN);
  out.cov.assign(p * p, kNaN);
  out.mu.assign(n, kNaN);
  out.theta = kNaN;
  out.se_theta = kNaN;
  out.loglik = kNaN;
  out.iter = 0;
  out.status = 0;

  std::vector<double> beta(p), eta(n), mu(n), lp(n), h(n), r(n), c(n);
  std::vector<double> g(p + 1), cross(p);
  std::vector<double> M((p + 1) * (p + 1)), L;

  // Starting values of the coefficients.
  if (start != nullptr) {
    for (std::size_t j = 0; j < p; ++j) {
      beta[j] = start[j];
    }
  } else {
    // One weighted least squares step of the Poisson fit from mu = y + 0.1,
    // as in the initialization of poisson() in stats::glm().
    for (std::size_t i = 0; i < n; ++i) {
      const double m0 = y[i] + 0.1;
      h[i] = w[i] * m0;
      r[i] = h[i] * (std::log(m0) - offset[i] + (y[i] - m0) / m0);
    }
    L.assign(p * p, 0.0);
    weighted_crossprod(X, n, p, h, L, p);
    if (!cholesky(L, p)) {
      out.status = 2;
      return;
    }
    for (std::size_t j = 0; j < p; ++j) {
      const double* xj = X + n * j;
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s += xj[i] * r[i];
      }
      beta[j] = s;
    }
    chol_solve(L, p, beta);
    // Further iteratively reweighted least squares steps of the Poisson
    // fit. The Newton iteration for the negative binomial model converges
    // in fewer steps from the Poisson estimates than from the first step.
    for (int k = 0; k < kPoissonSteps; ++k) {
      linear_predictor(X, n, p, beta, offset, eta);
      bool finite = true;
      for (std::size_t i = 0; i < n; ++i) {
        const double m = std::exp(eta[i]);
        if (!(m > 0.0) || !std::isfinite(m)) {
          finite = false;
          break;
        }
        h[i] = w[i] * m;
        r[i] = h[i] * (eta[i] - offset[i]) + w[i] * (y[i] - m);
      }
      if (!finite) {
        break;
      }
      L.assign(p * p, 0.0);
      weighted_crossprod(X, n, p, h, L, p);
      if (!cholesky(L, p)) {
        break;
      }
      std::vector<double> next(p);
      double change = 0.0;
      for (std::size_t j = 0; j < p; ++j) {
        const double* xj = X + n * j;
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          s += xj[i] * r[i];
        }
        next[j] = s;
      }
      chol_solve(L, p, next);
      for (std::size_t j = 0; j < p; ++j) {
        if (!std::isfinite(next[j])) {
          finite = false;
        }
        change = std::max(change, std::fabs(next[j] - beta[j]));
      }
      if (!finite) {
        break;
      }
      beta.swap(next);
      if (change < 1e-3) {
        break;
      }
    }
  }
  linear_predictor(X, n, p, beta, offset, eta);

  // Starting value of theta: given, or the moment estimator used by
  // MASS::theta.ml().
  double theta = theta0;
  if (!(theta > 0.0) || !std::isfinite(theta)) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      if (w[i] != 0.0) {
        const double d = y[i] / std::exp(eta[i]) - 1.0;
        s += w[i] * d * d;
      }
    }
    theta = rs.weight_sum / s;
    if (!(theta > 0.0) || !std::isfinite(theta)) {
      theta = 1.0;
    }
    theta = std::min(std::max(theta, 1e-4), 1e6);
  }
  double phi = std::log(theta);
  double ll = evaluate(y, w, n, eta, theta, rs, mu, lp);
  if (!std::isfinite(ll)) {
    out.status = 4;
    return;
  }

  const std::size_t q = fix_theta ? p : p + 1;
  std::vector<double> delta(q), xd(n), eta_new(n), mu_new(n), lp_new(n);
  const double step_tol = std::sqrt(ctl.epsilon) / 10.0;
  bool converged = false;
  int iter = 0;
  int status = 1;

  while (iter < ctl.maxit) {
    ++iter;
    // Per-observation terms of the score and of the negative Hessian in
    // (beta, phi = log theta).
    double S = 0.0, dS = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      if (w[i] == 0.0) {
        r[i] = 0.0;
        c[i] = 0.0;
        h[i] = 0.0;
        continue;
      }
      const double ia = 1.0 / (theta + mu[i]);
      const double d = y[i] - mu[i];
      const double rr = w[i] * d * ia;
      r[i] = theta * rr;
      c[i] = rr * mu[i] * ia;
      h[i] = w[i] * theta * mu[i] * (y[i] + theta) * ia * ia;
      S -= w[i] * (lp[i] + d * ia);
      dS += w[i] * (mu[i] * ia / theta + d * ia * ia);
    }
    weighted_crossprod(X, n, p, h, M, q);
    for (std::size_t j = 0; j < p; ++j) {
      const double* xj = X + n * j;
      double s1 = 0.0, s2 = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s1 += xj[i] * r[i];
        s2 += xj[i] * c[i];
      }
      g[j] = s1;
      cross[j] = s2;
    }
    double g_phi = 0.0, h_phi = 0.0;
    if (!fix_theta) {
      double dg, tg;
      dispersion_derivatives(rs, theta, dg, tg);
      S += dg;
      dS += tg;
      g_phi = theta * S;
      h_phi = theta * theta * dS + theta * S;
      g[p] = g_phi;
      for (std::size_t j = 0; j < p; ++j) {
        M[p + q * j] = -theta * cross[j];
        M[j + q * p] = -theta * cross[j];
      }
      M[p + q * p] = -h_phi;
    }
    // Newton direction; when the negative Hessian is not positive definite,
    // Fisher scoring for beta and a bounded step for phi.
    L = M;
    for (std::size_t j = 0; j < q; ++j) {
      delta[j] = g[j];
    }
    if (cholesky(L, q)) {
      chol_solve(L, q, delta);
    } else {
      for (std::size_t i = 0; i < n; ++i) {
        h[i] = w[i] * theta * mu[i] / (theta + mu[i]);
      }
      L.assign(p * p, 0.0);
      weighted_crossprod(X, n, p, h, L, p);
      if (!cholesky(L, p)) {
        status = 2;
        break;
      }
      std::vector<double> head(g.begin(), g.begin() + p);
      chol_solve(L, p, head);
      std::copy(head.begin(), head.end(), delta.begin());
      if (!fix_theta) {
        delta[p] = (h_phi < 0.0) ? -g_phi / h_phi : (g_phi > 0.0 ? 1.0 : -1.0);
      }
    }
    if (!fix_theta) {
      delta[p] = std::min(std::max(delta[p], -5.0), 5.0);
    }
    // Change of the linear predictor along the direction.
    for (std::size_t i = 0; i < n; ++i) {
      xd[i] = 0.0;
    }
    for (std::size_t j = 0; j < p; ++j) {
      const double b = delta[j];
      const double* xj = X + n * j;
      for (std::size_t i = 0; i < n; ++i) {
        xd[i] += xj[i] * b;
      }
    }
    // Step halving until the log-likelihood does not decrease.
    double t = 1.0, ll_new = ll, theta_new = theta;
    bool accepted = false;
    const double slack = 1e-12 * (std::fabs(ll) + 1.0);
    for (int k = 0; k < 40; ++k) {
      for (std::size_t i = 0; i < n; ++i) {
        eta_new[i] = eta[i] + t * xd[i];
      }
      theta_new = fix_theta ? theta : std::exp(phi + t * delta[p]);
      if (theta_new > 0.0 && std::isfinite(theta_new)) {
        ll_new = evaluate(y, w, n, eta_new, theta_new, rs, mu_new, lp_new);
        if (std::isfinite(ll_new) && ll_new >= ll - slack) {
          accepted = true;
          break;
        }
      }
      t *= 0.5;
    }
    if (!accepted) {
      status = 3;
      break;
    }
    double change = 0.0;
    for (std::size_t j = 0; j < q; ++j) {
      change = std::max(change, std::fabs(t * delta[j]));
    }
    for (std::size_t j = 0; j < p; ++j) {
      beta[j] += t * delta[j];
    }
    const double dll = std::fabs(ll_new - ll);
    eta.swap(eta_new);
    mu.swap(mu_new);
    lp.swap(lp_new);
    theta = theta_new;
    phi = std::log(theta);
    ll = ll_new;
    if (dll <= ctl.epsilon * (std::fabs(ll) + 0.1) && change <= step_tol) {
      converged = true;
      status = 0;
      break;
    }
  }

  out.iter = iter;
  out.status = converged ? 0 : status;
  if (status == 2) {
    return;
  }
  // Inverse expected information for beta, as reported by MASS::glm.nb():
  // X' W X with W = w mu theta / (theta + mu). Observed information for
  // theta at the fitted means, as in MASS::theta.ml().
  double dS = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double ia = 1.0 / (theta + mu[i]);
    h[i] = w[i] * theta * mu[i] * ia;
    if (w[i] != 0.0) {
      dS += w[i] * (mu[i] * ia / theta + (y[i] - mu[i]) * ia * ia);
    }
  }
  L.assign(p * p, 0.0);
  weighted_crossprod(X, n, p, h, L, p);
  if (cholesky(L, p)) {
    chol_inverse(L, p, out.cov);
  } else {
    out.status = 2;
  }
  if (!fix_theta) {
    double dg, tg;
    dispersion_derivatives(rs, theta, dg, tg);
    dS += tg;
    out.se_theta = (dS < 0.0) ? std::sqrt(-1.0 / dS) : kNaN;
  }
  out.beta = beta;
  out.mu = mu;
  out.theta = theta;
  out.loglik = ll;
}

}  // namespace fastnb
