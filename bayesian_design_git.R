# ============================================================
# Second-order Scheffé + Mixed Logit Model
# Bayesian D-optimal & Bayesian I-optimal Designs
# ============================================================
#
# Bayesian Criteria (Expectation over prior π(μ,σ), outer Halton approx):
#   D_B = log( (1/R) Σ [det(I)]^{-1/(2r)} )
#   I_B = (1/R) Σ tr[I^{-1}_{μμ} · W_u]
#
# Dependencies: Rcpp, RcppArmadillo, MASS, randtoolbox
# C++ core file: bayesian_core.cpp (must be in the same directory)
# ============================================================
library(Rcpp)
library(RcppArmadillo)
library(MASS)
library(randtoolbox)

# --- Compile C++ core computation module ---
# bayesian_core.cpp provides the following functions:
#   compute_I_s_cpp()           - Information matrix contribution of a single choice set
#   build_cache_cpp()           - Build cache for all prior draws
#   update_cache_s_cpp()        - Incremental cache update
#   compute_bayesian_D_from_cache() - Bayesian D criterion
#   compute_bayesian_I_from_cache() - Bayesian I criterion
#   coord_exchange_cpp()        - Full coordinate exchange algorithm
sourceCpp("bayesian_core_git.cpp")


# ============================================================
# Part 1: Experimental Parameter Setup
# ============================================================

q <- 3       
J <- 2       
S <- 16      
r <- q * (q + 1) / 2 - 1
# Component lower bound constraints (original component space)
# Pseudo-component transformation: x_i = (a_i - L_i) / (1 - L_sum)
L <- c(0.30, 0.15, 0.10)
L_sum <- sum(L)  # 0.55


# ============================================================
# Part 2: Prior Distribution Setup
# ============================================================
# Reference: Ruseckaite et al. (2017) and Becerra & Goos (2021)
mu_0 <- c(1.36, 1.57, 2.47, -0.43, 0.50)   # μ_0: Prior mean for mean parameters
sigma_0 <- pmax(abs(mu_0) * 0.3, 0.15)     # σ_0: Prior mean for standard deviation parameters
kappa <- 1.0  # Prior uncertainty (larger means more uncertainty)  


# ============================================================
# Part 3: Halton Sequence Sampling
# ============================================================
# Two-layer sampling structure:
#   Outer R_prior: Draw from π(μ,σ) → Bayesian criterion integration
#   Inner R_v:     Draw from N(0,I) → Mixed logit info matrix integration

R_prior <- 50  # Number of outer prior draws (adjustable: 32/64/128)
R_v <- 250     # Number of inner individual heterogeneity draws (adjustable: 32/64/128)

# Draw from normal prior of μ (using Halton + qnorm) ---
mu_draws <- matrix(0, R_prior, r)
for (i in 1:r) {
  # Use different Halton starting bases for each dimension to avoid correlation
  h_mu <- halton(n = R_prior, dim = 1, start = i)
  mu_draws[, i] <- mu_0[i] + sqrt(kappa) * qnorm(h_mu)
}

# Draw from inverse-gamma prior of σ (IG(a, b_i)) ---
a <- 3               # Shape parameter (fixed)
lam <- 1             # Dispersion control factor (similar to kappa)
sigma_draws <- matrix(0, R_prior, r)
for (i in 1:r) {
  b_i <- sigma_0[i] * (a - 1) * lam   # Scale parameter
  # Generate uniform Halton numbers and transform to inverse-gamma variables
  h_sigma <- halton(n = R_prior, dim = 1, start = r + i)  # Offset to avoid overlap with mu
  # If X ~ Gamma(a, rate = b_i), then 1/X ~ IG(a, b_i)
  sigma_draws[, i] <- 1 / qgamma(p = 1 - h_sigma, shape = a, rate = b_i)
  # Note: qgamma(1 - u) can be replaced by qgamma(u, lower.tail = FALSE)
}

set.seed(2025)
v_draws <- qnorm(halton(n = R_v, dim = r))


# ============================================================
# Part 4: Moment Matrix W_u (for I-criterion)
# ============================================================
# W_u = ∫_χ f(x)f(x)^T dx (integration over the simplex)

simplex_int <- function(powers, q_val = 3) {
  prod(gamma(powers + 1)) / gamma(sum(powers) + q_val)
}
powers_list <- list(c(1,0,0), c(0,1,0), c(1,1,0), c(1,0,1), c(0,1,1))
W_u <- matrix(0, r, r)
for (i in 1:r) for (j in 1:r) {
  W_u[i, j] <- simplex_int(powers_list[[i]] + powers_list[[j]])
}


# ============================================================
# Part 5: Helper Functions
# ============================================================

pseudo_to_original <- function(x, L, L_sum) {
  L + (1 - L_sum) * x
}

make_design_table <- function(X_array, S, J, L, L_sum) {
  rows <- list(); idx <- 1
  for (s in 1:S) for (j in 1:J) {
    x <- X_array[j, , s]
    a <- pseudo_to_original(x, L, L_sum)
    rows[[idx]] <- data.frame(
      Choice_Set = s, Alternative = j,
      x1_pseudo = round(x[1], 4), x2_pseudo = round(x[2], 4),
      x3_pseudo = round(x[3], 4),
      a1_mango = round(a[1], 4), a2_currant = round(a[2], 4),
      a3_lemon = round(a[3], 4)
    )
    idx <- idx + 1
  }
  do.call(rbind, rows)
}


# ============================================================
# Part 6: Multi-start Bayesian Coordinate Exchange
# ============================================================

run_bayesian <- function(criterion_int,   # 0=D, 1=I
                         criterion_name,  # "D" or "I"
                         n_starts,        # Number of random starts
                         seed_base,       # Random seed
                         max_it = 50,     # Max iterations
                         n_cox_points = 50, # Number of Cox direction candidate points
                         lambda = 1e-10) { # Regularization parameter
  
  set.seed(seed_base)
  seeds_vec <- sample.int(1e4, n_starts)
  
  cat(sprintf("\n========================================\n"))
  cat(sprintf("Bayesian %s-optimal design: %d random starts\n", criterion_name, n_starts))
  cat(sprintf("R_prior=%d, R_v=%d, max_it=%d, n_cox=%d, λ=%.0e\n",
              R_prior, R_v, max_it, n_cox_points, lambda))
  cat(sprintf("========================================\n"))
  
  all_crit <- numeric(n_starts)
  all_X <- vector("list", n_starts)
  all_history <- vector("list", n_starts)
  
  t_start <- Sys.time()
  
  for (idx in 1:n_starts) {
    set.seed(seeds_vec[idx])
    X_init <- array(0, dim = c(J, q, S))
    for (s in 1:S) for (j in 1:J) {
      temp <- runif(q); X_init[j, , s] <- temp / sum(temp)
    }
    
    cat(sprintf("\n--- Start %d/%d ---\n", idx, n_starts))
    
    result <- tryCatch(
      coord_exchange_cpp(X_init, S, J, q, mu_draws, sigma_draws, v_draws,
                         criterion = criterion_int, W_u = W_u,
                         max_it = as.integer(max_it),
                         n_cox_points = as.integer(n_cox_points),
                         lambda = lambda, verbose = 1L),
      error = function(e) {
        cat(sprintf("  Error: %s\n", e$message))
        list(X = X_init, criterion_value = Inf, history = c(Inf))
      }
    )
    
    all_X[[idx]] <- result$X
    all_crit[idx] <- result$criterion_value
    all_history[[idx]] <- result$history
    
    elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
    remaining <- elapsed / idx * (n_starts - idx)
    cat(sprintf("  %s=%.6f | Elapsed: %.1f mins, Estimated remaining: %.1f mins\n",
                criterion_name, result$criterion_value, elapsed, remaining))
  }
  
  elapsed_total <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  best_idx <- which.min(all_crit)
  
  cat(sprintf("\n========================================\n"))
  cat(sprintf("Bayesian %s-optimal design completed!\n", criterion_name))
  cat(sprintf("  Best start: %d, Best criterion value: %.6f\n", best_idx, all_crit[best_idx]))
  cat(sprintf("  Total time: %.1f mins\n", elapsed_total))
  cat(sprintf("========================================\n"))
  
  list(X = all_X[[best_idx]], criterion_value = all_crit[best_idx],
       history = all_history[[best_idx]], best_start_idx = best_idx,
       all_crit_values = all_crit, elapsed_min = elapsed_total)
}


# ============================================================
# Part 7: Execution
# ============================================================
n_random_starts <- 10  # Set to 10 for testing, increase to 80 for better results

# --- Bayesian D-optimal ---
result_D <- run_bayesian(0L, "D", n_random_starts, 2024)
design_D <- make_design_table(result_D$X, S, J, L, L_sum)
write.csv(design_D, "bayesian_D_optimal_design.csv", row.names = FALSE)
cat("\nBayesian D-optimal Design Table:\n"); print(design_D)

write.csv(data.frame(Start = 1:n_random_starts, D_criterion = result_D$all_crit_values),
          "bayesian_D_all_starts.csv", row.names = FALSE)
write.csv(data.frame(Iteration = 0:(length(result_D$history)-1), D_criterion = result_D$history),
          "bayesian_D_convergence.csv", row.names = FALSE)

# --- Bayesian I-optimal ---
result_I <- run_bayesian(1L, "I", n_random_starts, 2025)
design_I <- make_design_table(result_I$X, S, J, L, L_sum)
write.csv(design_I, "bayesian_I_optimal_design.csv", row.names = FALSE)
cat("\nBayesian I-optimal Design Table:\n"); print(design_I)

write.csv(data.frame(Start = 1:n_random_starts, I_criterion = result_I$all_crit_values),
          "bayesian_I_all_starts.csv", row.names = FALSE)
write.csv(data.frame(Iteration = 0:(length(result_I$history)-1), I_criterion = result_I$history),
          "bayesian_I_convergence.csv", row.names = FALSE)


# ============================================================
# Part 8: Cross-Evaluation and Summary
# ============================================================

cache_D <- build_cache_cpp(result_D$X, mu_draws, sigma_draws, v_draws)
cache_I <- build_cache_cpp(result_I$X, mu_draws, sigma_draws, v_draws)

D_of_D <- compute_bayesian_D_from_cache(cache_D, 1e-10)
I_of_D <- compute_bayesian_I_from_cache(cache_D, W_u, 1e-10)
D_of_I <- compute_bayesian_D_from_cache(cache_I, 1e-10)
I_of_I <- compute_bayesian_I_from_cache(cache_I, W_u, 1e-10)

# Summary of Bayesian optimal designs
cat(sprintf("\n                 D-criterion    I-criterion\n"))
cat(sprintf("D-optimal design:      %.6f    %.6f\n", D_of_D, I_of_D))
cat(sprintf("I-optimal design:      %.6f    %.6f\n", D_of_I, I_of_I))
cat(sprintf("\nD-efficiency (I design vs D design): %.4f\n", exp(D_of_D) / exp(D_of_I)))
cat(sprintf("I-efficiency (D design vs I design): %.4f\n", I_of_I / I_of_D))
cat(sprintf("\nTotal time: D=%.1f mins, I=%.1f mins\n", result_D$elapsed_min, result_I$elapsed_min))

summary_df <- data.frame(
  Design = c("Bayesian D-optimal", "Bayesian I-optimal"),
  D_criterion = c(D_of_D, D_of_I),
  I_criterion = c(I_of_D, I_of_I),
  Time_min = c(result_D$elapsed_min, result_I$elapsed_min),
  Best_start = c(result_D$best_start_idx, result_I$best_start_idx)
)
write.csv(summary_df, "bayesian_design_summary.csv", row.names = FALSE)


