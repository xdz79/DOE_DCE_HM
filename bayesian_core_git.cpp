// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// Compute the information matrix contribution I_s (2r x 2r) for a single choice set
// X_s: J x q matrix (pseudo-components)
// mu: r vector, sigma: r vector
// v_draws: R_v x r matrix
// [[Rcpp::export]]
arma::mat compute_I_s_cpp(const arma::mat& X_s,
                          const arma::vec& mu,
                          const arma::vec& sigma,
                          const arma::mat& v_draws) {
  int J = X_s.n_rows;
  int r = mu.n_elem;
  int R_v = v_draws.n_rows;
  
  // Build F_s: J x r
  arma::mat F_s(J, r);
  for (int j = 0; j < J; j++) {
    double x1 = X_s(j, 0);
    double x2 = X_s(j, 1);
    double x3 = X_s(j, 2);
    F_s(j, 0) = x1;
    F_s(j, 1) = x2;
    F_s(j, 2) = x1 * x2;
    F_s(j, 3) = x1 * x3;
    F_s(j, 4) = x2 * x3;
  }
  
  // Precompute Fmu = F_s * mu, Fsigma = F_s * diag(sigma)
  arma::vec Fmu = F_s * mu;
  arma::mat Fsigma = F_s * diagmat(sigma);
  
  arma::mat M_s(J, r, fill::zeros);
  arma::mat Q_s(J, r, fill::zeros);
  arma::vec pi_vec(J, fill::zeros);
  
  for (int i = 0; i < R_v; i++) {
    arma::vec v = v_draws.row(i).t();
    
    // utilities = Fmu + Fsigma * v
    arma::vec utilities = Fmu + Fsigma * v;
    
    // softmax (numerically stable)
    double max_u = utilities.max();
    arma::vec exp_u = exp(utilities - max_u);
    double sum_exp = accu(exp_u);
    arma::vec p_v = exp_u / sum_exp;
    
    // core_F = diag(p) * F - p * (p' * F)
    arma::mat pF = F_s.each_col() % p_v;       // J x r
    arma::rowvec ptF = p_v.t() * F_s;           // 1 x r
    arma::mat core_F = pF - p_v * ptF;          // J x r
    
    // core_FV = core_F * diag(v) = multiply each column of core_F by v
    arma::mat core_FV = core_F.each_row() % v.t();
    
    M_s += core_F;
    Q_s += core_FV;
    pi_vec += p_v;
  }
  
  M_s /= R_v;
  Q_s /= R_v;
  pi_vec /= R_v;
  
  // Pi_inv
  arma::vec pi_safe = arma::clamp(pi_vec, 1e-12, 1e12);
  arma::mat Pi_inv = diagmat(1.0 / pi_safe);
  
  // Block matrices
  arma::mat MtPM = M_s.t() * Pi_inv * M_s;
  arma::mat MtPQ = M_s.t() * Pi_inv * Q_s;
  arma::mat QtPQ = Q_s.t() * Pi_inv * Q_s;
  
  arma::mat I_s(2*r, 2*r);
  I_s.submat(0, 0, r-1, r-1) = MtPM;
  I_s.submat(0, r, r-1, 2*r-1) = MtPQ;
  I_s.submat(r, 0, 2*r-1, r-1) = MtPQ.t();
  I_s.submat(r, r, 2*r-1, 2*r-1) = QtPQ;
  
  return I_s;
}


// Build the full cache: return a list of R_prior entries, each containing S I_s matrices
// X_array: q x J x S (note the dimension order when passed from R)
// [[Rcpp::export]]
List build_cache_cpp(const arma::cube& X_cube,
                     const arma::mat& mu_draws,
                     const arma::mat& sigma_draws,
                     const arma::mat& v_draws) {
  int S = X_cube.n_slices;
  int R_prior = mu_draws.n_rows;
  
  List cache(R_prior);
  
  for (int d = 0; d < R_prior; d++) {
    arma::vec mu_d = mu_draws.row(d).t();
    arma::vec sigma_d = sigma_draws.row(d).t();
    
    List I_s_list(S);
    for (int s = 0; s < S; s++) {
      I_s_list[s] = compute_I_s_cpp(X_cube.slice(s), mu_d, sigma_d, v_draws);
    }
    cache[d] = I_s_list;
  }
  
  return cache;
}


// Compute the Bayesian D criterion from the cache
// [[Rcpp::export]]
double compute_bayesian_D_from_cache(const List& cache, double lambda) {
  int R_prior = cache.size();
  List first_list = cache[0];
  arma::mat first_mat = as<arma::mat>(first_list[0]);
  int two_r = first_mat.n_rows;
  
  arma::vec det_inv_values(R_prior);
  arma::mat I_lambda = lambda * arma::eye(two_r, two_r);
  
  for (int d = 0; d < R_prior; d++) {
    List I_s_list = cache[d];
    int S = I_s_list.size();
    
    arma::mat I_total(two_r, two_r, fill::zeros);
    for (int s = 0; s < S; s++) {
      I_total += as<arma::mat>(I_s_list[s]);
    }
    I_total += I_lambda;
    
    double log_det_val;
    double sign;
    log_det(log_det_val, sign, I_total);
    
    if (sign <= 0 || !std::isfinite(log_det_val)) {
      det_inv_values(d) = 1e20;
    } else {
      det_inv_values(d) = std::exp(-log_det_val / two_r);
    }
  }
  
  double mean_val = arma::mean(det_inv_values);
  if (mean_val <= 0 || !std::isfinite(mean_val)) return 1e30;
  return std::log(mean_val);
}


// Compute the Bayesian I criterion from the cache
// [[Rcpp::export]]
double compute_bayesian_I_from_cache(const List& cache, const arma::mat& W_u, double lambda) {
  int R_prior = cache.size();
  List first_list = cache[0];
  arma::mat first_mat = as<arma::mat>(first_list[0]);
  int two_r = first_mat.n_rows;
  int r = two_r / 2;
  
  arma::vec trace_values(R_prior);
  arma::mat I_lambda = lambda * arma::eye(two_r, two_r);
  
  for (int d = 0; d < R_prior; d++) {
    List I_s_list = cache[d];
    int S = I_s_list.size();
    
    arma::mat I_total(two_r, two_r, fill::zeros);
    for (int s = 0; s < S; s++) {
      I_total += as<arma::mat>(I_s_list[s]);
    }
    I_total += I_lambda;
    
    arma::mat I_inv;
    bool ok = arma::inv(I_inv, I_total);
    
    if (!ok) {
      ok = arma::pinv(I_inv, I_total);
    }
    
    if (ok) {
      arma::mat I_inv_mu = I_inv.submat(0, 0, r-1, r-1);
      double val = arma::trace(I_inv_mu * W_u);
      trace_values(d) = (std::isfinite(val) && val > 0) ? val : 1e10;
    } else {
      trace_values(d) = 1e10;
    }
  }
  
  return arma::mean(trace_values);
}


// Update the s-th choice set in the cache (all prior draws)
// [[Rcpp::export]]
List update_cache_s_cpp(List cache,
                        const arma::mat& X_s_new,
                        int s_idx,  // 0-based index
                        const arma::mat& mu_draws,
                        const arma::mat& sigma_draws,
                        const arma::mat& v_draws) {
  int R_prior = cache.size();
  
  for (int d = 0; d < R_prior; d++) {
    List I_s_list = Rcpp::clone(as<List>(cache[d]));
    arma::vec mu_d = mu_draws.row(d).t();
    arma::vec sigma_d = sigma_draws.row(d).t();
    I_s_list[s_idx] = compute_I_s_cpp(X_s_new, mu_d, sigma_d, v_draws);
    cache[d] = I_s_list;
  }
  
  return cache;
}


// Full coordinate exchange algorithm (everything in C++)
// [[Rcpp::export]]
List coord_exchange_cpp(arma::cube X_init,
                        int S, int J, int q,
                        const arma::mat& mu_draws,
                        const arma::mat& sigma_draws,
                        const arma::mat& v_draws,
                        int criterion,  // 0=D, 1=I
                        const arma::mat& W_u,
                        int max_it,
                        int n_cox_points,
                        double lambda,
                        int verbose) {
  
  arma::cube X_best = X_init;
  
  // Build the initial cache
  List cache_best = build_cache_cpp(X_best, mu_draws, sigma_draws, v_draws);
  
  double obj_best;
  if (criterion == 0) {
    obj_best = compute_bayesian_D_from_cache(cache_best, lambda);
  } else {
    obj_best = compute_bayesian_I_from_cache(cache_best, W_u, lambda);
  }
  
  if (verbose >= 2) {
    Rcpp::Rcout << "  Initial criterion value = " << obj_best << std::endl;
  }
  
  std::vector<double> obj_history;
  obj_history.push_back(obj_best);
  
  // Cox candidates
  arma::vec cox_candidates = arma::linspace(0.01, 0.99, n_cox_points);
  
  for (int it = 0; it < max_it; it++) {
    double obj_start_it = obj_best;
    int n_imp = 0;
    
    for (int s = 0; s < S; s++) {
      for (int j = 0; j < J; j++) {
        for (int k = 0; k < q; k++) {
          
          arma::rowvec x_current = X_best.slice(s).row(j);
          double x_k_old = x_current(k);
          
          for (int c = 0; c < n_cox_points; c++) {
            double cand = cox_candidates(c);
            if (std::abs(cand - x_k_old) < 1e-8) continue;
            
            arma::rowvec x_new = x_current;
            
            if (std::abs(1.0 - x_k_old) < 1e-8) {
              x_new(k) = cand;
              double rest = (1.0 - cand) / (q - 1);
              for (int kk = 0; kk < q; kk++) {
                if (kk != k) x_new(kk) = rest;
              }
            } else {
              double delta = cand - x_k_old;
              x_new(k) = cand;
              for (int kk = 0; kk < q; kk++) {
                if (kk != k) {
                  x_new(kk) = x_current(kk) * (1.0 - delta / (1.0 - x_k_old));
                }
              }
            }
            
            // Ensure non-negativity
            for (int kk = 0; kk < q; kk++) {
              if (x_new(kk) < 0) x_new(kk) = 0;
            }
            
            // Check that the sum equals 1
            double s_sum = arma::accu(x_new);
            if (std::abs(s_sum - 1.0) > 1e-6) continue;
            
            // Build the trial choice set
            arma::mat X_trial_s = X_best.slice(s);
            X_trial_s.row(j) = x_new;
            
            // Incrementally update the cache
            List cache_trial = Rcpp::clone(cache_best);
            cache_trial = update_cache_s_cpp(cache_trial, X_trial_s, s,
                                             mu_draws, sigma_draws, v_draws);
            
            double obj_trial;
            if (criterion == 0) {
              obj_trial = compute_bayesian_D_from_cache(cache_trial, lambda);
            } else {
              obj_trial = compute_bayesian_I_from_cache(cache_trial, W_u, lambda);
            }
            
            if (obj_trial < obj_best) {
              obj_best = obj_trial;
              X_best.slice(s).row(j) = x_new;
              cache_best = cache_trial;
              n_imp++;
            }
          }
        }
      }
    }
    
    obj_history.push_back(obj_best);
    double improvement = obj_start_it - obj_best;
    
    if (verbose >= 1) {
      Rcpp::Rcout << "  Iteration " << (it+1) << "/" << max_it
                  << ": criterion=" << obj_best
                  << ", improvement=" << improvement
                  << ", n_improvements=" << n_imp << std::endl;
    }
    
    if (std::abs(improvement) < 1e-6) {
      if (verbose >= 1) Rcpp::Rcout << "  Converged!" << std::endl;
      break;
    }
  }
  
  return List::create(
    Named("X") = X_best,
    Named("criterion_value") = obj_best,
    Named("history") = wrap(obj_history)
  );
}