rm(list=ls())
#install.packages("remotes")  # Install remotes first
#install.packages("opdesmixr")
#library(remotes)
#library(opdesmixr)
# Note on Rtools: If Rtools is not recognized, downgrade R to 4.3.3 and use rtools43.
# Run remotes::install_github("mariobecerra/opdesmixr") in the console to install successfully.
# Note on Windows Security: If blocked, go to Windows Security Center -> Add an exclusion.

#packageVersion("opdesmixr")

#library(tidyverse)
#library(here)
library(mvtnorm)
library(matrixcalc)
library(MASS)
library(randtoolbox)


# ============================================================
# Second-order Scheffé + Mixed Logit Model
# Local D-optimal & Local I-optimal Designs (Coordinate Exchange Algorithm)
# ============================================================
#
# Model: Second-order Scheffé model + Mixed Logit
#
# Utility function (using the q-th component as the baseline):
#   U_{njs} = μ_q + V_{qn}σ_q
#           + Σ_{i=1}^{q-1} (μ_i^* + V_i^* σ_i^*) x_{ijs}
#           + ΣΣ_{i<k} (μ_{ik} + V_{ikn} σ_{ik}) x_{ijs} x_{kjs}
#   where μ_i^* = μ_i - μ_q, V_i^* σ_i^* = V_i σ_i - V_q σ_q
#   The constant term μ_q is omitted in the choice model
#
# Model vector:
#   f(x) = (x1, x2, x1*x2, x1*x3, x2*x3)^T, where x3 = 1-x1-x2
#
# Parameter vector (r=5 means + r=5 std devs, total 2r=10):
#   β = (μ_1^*, μ_2^*, μ_{12}, μ_{13}, μ_{23},
#        σ_1^*, σ_2^*, σ_{12}, σ_{13}, σ_{23})^T
#
# Information matrix: 
#   I(μ,σ|X) = N · Σ_s [M_s^T Π_s^{-1} M_s,  M_s^T Π_s^{-1} Q_s]
#                       [Q_s^T Π_s^{-1} M_s,  Q_s^T Π_s^{-1} Q_s]
#
# Criteria:
#   Local D-optimal: D = log(det[I(μ,σ|X)]^{-1/(2r)})
#   Local I-optimal: I = tr(I^{-1}_{μμ}(μ,σ|X) · W_u)
#     where W_u = ∫_χ f(x)f(x)^T dx is the moment matrix
#
# Constraints: a1 >= 0.30, a2 >= 0.15, a3 >= 0.10
#       via pseudo-component transformation: x_i = (a_i - L_i) / (1 - L)
# ============================================================


# ============================================================
# Part 1: Setup Experimental Parameters
# ============================================================
q <- 3       # Number of components
J <- 2       # Number of alternatives per choice set
S <- 16      # Number of choice sets
order <- 2   # Second-order Scheffé model
r <- q * (q + 1) / 2 - 1  # Number of parameters r = 5
L <- c(0.30, 0.15, 0.10)  # Lower bounds constraints
L_sum <- sum(L)  # 0.55
lambda_val <- 1e-10

cat(sprintf("Experiment Setup: q=%d, J=%d, S=%d, r=%d, Information Matrix Dimension=%dx%d\n", q, J, S, r, 2*r, 2*r))
cat(sprintf("Component lower bounds: a1>=%.2f, a2>=%.2f, a3>=%.2f, L_sum=%.2f\n", L[1], L[2], L[3], L_sum))
cat(sprintf("Pseudo-component transformation: x_i = (a_i - L_i) / (1 - %.2f)\n\n", L_sum))


# Fixed parameter values for local design
mu_local <- c(1.36, 1.57, 2.47, -0.43, 0.50)
sigma_local <- pmax(abs(mu_local) * 0.3, 0.15) # sigma_local = c(0.408, 0.471, 0.741, 0.15, 0.15)

cat("Local design parameters:\n")
cat(sprintf("  mu = (%s)\n", paste(round(mu_local, 3), collapse = ", ")))
cat(sprintf("  sigma = (%s)\n\n", paste(round(sigma_local, 3), collapse = ", ")))

# Halton sampling for integration
n_draws_v <- 250
set.seed(2024)
v_draws <- qnorm(halton(n = n_draws_v, dim = r))
cat(sprintf("Halton sampling: %d vectors of v (dimension %d)\n\n", n_draws_v, r))



# ============================================================
# Part 2: Define Functions
# ============================================================

# --- 2.1 Model Expansion ---
get_f_x <- function(x) {
  return(c(x[1], x[2], x[1]*x[2], x[1]*x[3], x[2]*x[3]))
}

# --- 2.2 Compute M_s and Q_s ---
compute_Ms_Qs <- function(X_s, mu, sigma, v_draws) {
  J_loc <- nrow(X_s)
  r_loc <- length(mu)
  R_loc <- nrow(v_draws)
  F_s <- t(apply(X_s, 1, get_f_x)) 
  M_s <- matrix(0, J_loc, r_loc)
  Q_s <- matrix(0, J_loc, r_loc)
  pi_vec <- rep(0, J_loc)
  
  for (i in 1:R_loc) {
    v <- v_draws[i, ]
    V_mat <- diag(v)
    beta_n <- mu + V_mat %*% sigma
    utilities <- F_s %*% beta_n
    exp_u <- exp(utilities - max(utilities)) 
    p_v <- as.vector(exp_u / sum(exp_u))
    core <- diag(p_v) - p_v %*% t(p_v)
    
    M_s <- M_s + core %*% F_s
    Q_s <- Q_s + core %*% F_s %*% V_mat
    pi_vec <- pi_vec + p_v
  }
  
  M_s <- M_s / R_loc
  Q_s <- Q_s / R_loc
  pi_vec <- pi_vec / R_loc
  Pi_s <- diag(pi_vec)
  
  return(list(M_s = M_s, Q_s = Q_s, Pi_s = Pi_s))
}

# --- 2.3 Compute Full Information Matrix ---
compute_info_matrix <- function(X_array, mu, sigma, v_draws, N = 1) {
  S_loc <- dim(X_array)[3]
  r_loc <- length(mu)
  I_total <- matrix(0, 2 * r_loc, 2 * r_loc)
  
  for (s in 1:S_loc) {
    result <- compute_Ms_Qs(X_array[, , s], mu, sigma, v_draws)
    M_s <- result$M_s
    Q_s <- result$Q_s
    Pi_s <- result$Pi_s
    # 如果全局环境里有 lambda_val 就用它，否则默认用 1e-10
    if (exists("lambda_val", envir = .GlobalEnv)) {
      current_lambda <- get("lambda_val", envir = .GlobalEnv)
    } else {
      current_lambda <- 1e-10
    }
    Pi_s_inv <- solve(Pi_s + diag(current_lambda, nrow(Pi_s)))  
    
    block_11 <- t(M_s) %*% Pi_s_inv %*% M_s 
    block_12 <- t(M_s) %*% Pi_s_inv %*% Q_s
    block_21 <- t(Q_s) %*% Pi_s_inv %*% M_s
    block_22 <- t(Q_s) %*% Pi_s_inv %*% Q_s
    
    I_s <- rbind(cbind(block_11, block_12), cbind(block_21, block_22))
    I_total <- I_total + I_s
  }
  
  return(N * I_total)
}

# --- 2.4 Local D-Criterion ---
compute_local_D <- function(X_array, mu, sigma, v_draws) {
  r_loc <- length(mu)
  two_r <- 2 * r_loc
  
  I_mat <- compute_info_matrix(X_array, mu, sigma, v_draws)
  log_det_result <- determinant(I_mat, logarithm = TRUE)
  
  if (log_det_result$sign < 0) return(Inf)
  
  log_det_val <- as.numeric(log_det_result$modulus)
  return(-log_det_val / two_r)
}

# --- 2.5 Moments Matrix W_u (Closed-form) ---
compute_moments_matrix <- function(q_val, r_val) {
  simplex_int <- function(powers) {
    num <- prod(gamma(powers + 1))
    den <- gamma(sum(powers) + q_val)
    return(num / den)
  }
  
  powers_list <- list(
    c(1, 0, 0),  # x1
    c(0, 1, 0),  # x2
    c(1, 1, 0),  # x1*x2
    c(1, 0, 1),  # x1*x3
    c(0, 1, 1)   # x2*x3
  )
  
  W <- matrix(0, r_val, r_val)
  for (i in 1:r_val) {
    for (j in 1:r_val) {
      combined_powers <- powers_list[[i]] + powers_list[[j]]
      W[i, j] <- simplex_int(combined_powers)
    }
  }
  return(W)
}

# --- 2.6 Local I-Criterion ---
compute_local_I <- function(X_array, mu, sigma, v_draws, W_u) {
  r_loc <- length(mu)
  I_mat <- compute_info_matrix(X_array, mu, sigma, v_draws)
  I_inv <- tryCatch(solve(I_mat), error = function(e) NULL)
  if (is.null(I_inv)) return(Inf)
  
  I_inv_mu <- I_inv[1:r_loc, 1:r_loc] 
  return(sum(diag(I_inv_mu %*% W_u)))
}


# ============================================================
# Part 3: Pseudo-component Transformation
# ============================================================
pseudo_to_original <- function(x, L, L_sum) {
  return(L + (1 - L_sum) * x)
}

original_to_pseudo <- function(a, L, L_sum) {
  return((a - L) / (1 - L_sum))
}


# ============================================================
# Part 4: Coordinate Exchange Algorithm (Single Start)
# ============================================================
run_coord_exch <- function(S, J, q, mu, sigma, v_draws,
                           criterion = "D", 
                           W_u = NULL,        
                           max_it = 10,
                           n_cox_points = 10,
                           seed = 2024,
                           verbose = FALSE) { # Added verbose flag to suppress output during multi-start
  set.seed(seed)
  
  if (criterion == "D") {
    obj_fun <- function(X_arr) compute_local_D(X_arr, mu, sigma, v_draws)
    crit_name <- "D"
  } else if (criterion == "I") {
    if (is.null(W_u)) stop("W_u required for I-criterion")
    obj_fun <- function(X_arr) compute_local_I(X_arr, mu, sigma, v_draws, W_u)
    crit_name <- "I"
  } else {
    stop("criterion must be 'D' or 'I'")
  }
  
  X_best <- array(0, dim = c(J, q, S))
  for (s in 1:S) {
    for (j in 1:J) {
      temp <- runif(q)
      X_best[j, , s] <- temp / sum(temp)
    }
  }
  
  obj_best <- obj_fun(X_best)
  if(verbose) cat(sprintf("[%s-optimal] Initial value = %.6f\n", crit_name, obj_best))
  obj_history <- c(obj_best)
  
  for (it in 1:max_it) {
    obj_start_it <- obj_best
    n_improvements <- 0
    
    for (s in 1:S) {
      for (j in 1:J) {
        for (k in 1:q) {
          x_current <- X_best[j, , s]
          x_k_old <- x_current[k]
          cox_candidates <- seq(0.01, 0.99, length.out = n_cox_points)
          
          for (cand in cox_candidates) {
            if (abs(cand - x_k_old) < 1e-8) next
            
            x_new <- x_current 
            
            if (abs(1 - x_k_old) < 1e-8) {
              x_new[k] <- cand
              x_new[-k] <- (1 - cand) / (q - 1)
            } else {
              delta <- cand - x_k_old
              x_new[k] <- cand
              x_new[-k] <- x_current[-k] * (1 - delta / (1 - x_k_old))
            }
            
            if (any(x_new < -1e-10) || any(x_new > 1 + 1e-10)) next 
            x_new <- pmax(x_new, 0) 
            if (abs(sum(x_new) - 1) > 1e-6) next
            
            X_trial <- X_best 
            X_trial[j, , s] <- x_new
            
            obj_trial <- obj_fun(X_trial)
            
            if (obj_trial < obj_best) {
              obj_best <- obj_trial
              X_best <- X_trial
              n_improvements <- n_improvements + 1
            }
          }
        }
      }
    }
    
    obj_history <- c(obj_history, obj_best)
    improvement <- obj_start_it - obj_best
    
    if(verbose) cat(sprintf("[%s-optimal] Iteration %d/%d, Criterion = %.6f, Improvement = %.6f\n",
                            crit_name, it, max_it, obj_best, improvement))
    
    if (abs(improvement) < 1e-6) {
      if(verbose) cat(sprintf("[%s-optimal] Converged!\n", crit_name))
      break
    }
  }
  
  return(list(X = X_best, criterion_value = obj_best, history = obj_history))
}

# ============================================================
# Part 5: Multi-Start Optimization Wrapper
# ============================================================
multi_start_optimization <- function(n_starts, S, J, q, mu, sigma, v_draws, criterion, W_u = NULL, max_it, n_cox_points) {
  crit_name <- criterion
  cat(sprintf("\nStarting Multi-Start Search for %s-optimal design with %d starts...\n", crit_name, n_starts))
  
  best_obj <- Inf
  best_X <- NULL
  best_res <- NULL
  
  start_time <- Sys.time()
  
  for (i in 1:n_starts) {
    cat(sprintf("  -> Start %d/%d... ", i, n_starts))
    
    res <- run_coord_exch(
      S = S, J = J, q = q, mu = mu, sigma = sigma, v_draws = v_draws,
      criterion = criterion, W_u = W_u, max_it = max_it, n_cox_points = n_cox_points,
      seed = 2023 + i, 
      verbose = T # Suppress iteration output for a cleaner multi-start log
    )
    
    cat(sprintf("Criterion value = %.6f\n", res$criterion_value))
    
    if (res$criterion_value < best_obj) {
      best_obj <- res$criterion_value
      best_X <- res$X
      best_res <- res
      cat("     [New Global Best Found]\n")
    }
  }
  
  end_time <- Sys.time()
  cat(sprintf("Multi-Start Search Finished. Total Time: %.1f mins. Best Criterion = %.6f\n\n", 
              as.numeric(difftime(end_time, start_time, units = "mins")), best_obj))
  
  return(best_res)
}


# ============================================================
# Part 6: Generate Design Table
# ============================================================
make_design_table <- function(X_array, S, J, L, L_sum) {
  design_table <- data.frame()
  for (s in 1:S) {
    for (j in 1:J) {
      x_pseudo <- X_array[j, , s]
      a_orig <- pseudo_to_original(x_pseudo, L, L_sum)
      
      row <- data.frame(
        Choice_Set   = s,
        Alternative  = j,
        x1_pseudo    = round(x_pseudo[1], 4),
        x2_pseudo    = round(x_pseudo[2], 4),
        x3_pseudo    = round(x_pseudo[3], 4),
        a1_mango     = round(a_orig[1], 4),
        a2_currant   = round(a_orig[2], 4),
        a3_lemon     = round(a_orig[3], 4)
      )
      design_table <- rbind(design_table, row)
    }
  }
  return(design_table)
}


# ============================================================
# Part 7: Compute Moments Matrix W_u
# ============================================================
W_u <- compute_moments_matrix(q, r)
cat("W_u (5x5):\n")
print(round(W_u, 6))
cat("\n")


# ============================================================
# Part 8: Run Local D-Optimal Design (Multi-Start)
# ============================================================
# Set number of random starts for D-optimal
n_starts_D <- 10 # You can increase this (e.g., 10 or 20) if you have time

result_D <- multi_start_optimization(
  n_starts = n_starts_D, S = S, J = J, q = q,
  mu = mu_local, sigma = sigma_local, v_draws = v_draws,
  criterion = "D",
  max_it = 50,
  n_cox_points = 50
)

cat(sprintf("Best Local D-Criterion = %.6f\n", result_D$criterion_value))

design_D <- make_design_table(result_D$X, S, J, L, L_sum)
write.csv(design_D, "local_D_optimal_design_multi.csv", row.names = FALSE)
cat("\nLocal D-optimal Design Table (Top 6 rows):\n")
print(head(design_D))

write.csv(data.frame(Iteration = 0:(length(result_D$history) - 1),
                     D_criterion = result_D$history), "local_D_convergence_multi.csv", row.names = FALSE)


# ============================================================
# Part 9: Run Local I-Optimal Design (Multi-Start)
# ============================================================
# Set number of random starts for I-optimal
n_starts_I <- 10 # You can increase this if needed

result_I <- multi_start_optimization(
  n_starts = n_starts_I, S = S, J = J, q = q,
  mu = mu_local, sigma = sigma_local, v_draws = v_draws,
  criterion = "I",
  W_u = W_u,
  max_it = 50,
  n_cox_points = 50
)

cat(sprintf("Best Local I-Criterion = %.6f\n", result_I$criterion_value))

design_I <- make_design_table(result_I$X, S, J, L, L_sum)
write.csv(design_I, "local_I_optimal_design_multi.csv", row.names = FALSE)
cat("\nLocal I-optimal Design Table (Top 6 rows):\n")
print(head(design_I))

write.csv(
  data.frame(Iteration = 0:(length(result_I$history) - 1),
             I_criterion = result_I$history),
  "local_I_convergence_multi.csv", row.names = FALSE
)


# ============================================================
# Part 10: Summary & Cross-Evaluation
# ============================================================
cat(sprintf("Best Local D-optimal: D = %.6f\n", result_D$criterion_value))
cat(sprintf("Best Local I-optimal: I = %.6f\n", result_I$criterion_value))

D_of_I_design <- compute_local_D(result_I$X, mu_local, sigma_local, v_draws)
I_of_D_design <- compute_local_I(result_D$X, mu_local, sigma_local, v_draws, W_u)

cat(sprintf("\nCross-Evaluation:\n"))
cat(sprintf("  I-criterion value of D-optimal design = %.6f\n", I_of_D_design))
cat(sprintf("  D-criterion value of I-optimal design = %.6f\n", D_of_I_design))

cat(sprintf("\nEfficiency Comparison:\n"))
cat(sprintf("  D-efficiency (I design / D design) = %.4f\n",
            exp(result_D$criterion_value) / exp(D_of_I_design)))
cat(sprintf("  I-efficiency (D design / I design) = %.4f\n",
            result_I$criterion_value / I_of_D_design))

summary_df <- data.frame(
  Design = c("Local D-optimal", "Local I-optimal"),
  D_criterion = c(result_D$criterion_value, D_of_I_design),
  I_criterion = c(I_of_D_design, result_I$criterion_value)
)
write.csv(summary_df, "local_design_summary_multi.csv", row.names = FALSE)
# 
