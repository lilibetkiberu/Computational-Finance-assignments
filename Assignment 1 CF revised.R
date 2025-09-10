## QUESTION 1
library(stats)   # density, rnorm
library(graphics) # layout, hist

set.seed(12345)

simulate_sv <- function(mu = 0.15,
                        vbar = 0.04,
                        delta_v = 0.2,
                        kappa = 1,
                        S0 = 0.5,
                        v0 = NULL,
                        rho = 0,
                        T = 1,
                        Nsteps = 1000,
                        Nsim = 10000) {
  if (is.null(v0)) v0 <- vbar
  dt <- T / Nsteps
  sqrt_dt <- sqrt(dt)
  
  # pre-allocate terminal S
  S_T <- numeric(Nsim)
  
  # We'll vectorize across sims for speed: simulate increments for all sims and steps
  # Generate matrix of dWv and independent normals for perpendicular component
  # Memory can be large: Nsim * Nsteps; to save memory we iterate over steps but vectorized across sims.
  S <- rep(S0, Nsim)
  v <- rep(v0, Nsim)
  
  for (i in 1:Nsteps) {
    # correlated Wiener increments:
    dWv <- rnorm(Nsim, mean = 0, sd = sqrt_dt)
    dWperp <- rnorm(Nsim, mean = 0, sd = sqrt_dt)
    dWs <- rho * dWv + sqrt(1 - rho^2) * dWperp
    
    # compute sqrt(v) using full truncation
    sv <- sqrt(pmax(v, 0))
    
    # update volatility (CIR-like with diffusion delta_v * sqrt(v) dWv)
    v <- v + kappa * (vbar - v) * dt + delta_v * sv * dWv
    
    # ensure v is not extremely negative (full truncation prevents huge imaginary sqrt)
    # (we keep v as-is; sqrt used next step will use pmax(v,0))
    
    # update stock
    S <- S * (1 + mu * dt + sv * dWs)
  }
  
  return(S)
}

# helper: compute lognormal parameters from sample mean & var of S
lognormal_params_from_meanvar <- function(mean_S, var_S) {
  sigma2 <- log(1 + var_S / (mean_S^2))
  mu_ln <- log(mean_S) - 0.5 * sigma2
  list(mu_ln = mu_ln, sigma = sqrt(sigma2))
}

# helper: produce plots comparing empirical density with fitted lognormal
plot_results <- function(S_vec, title_main) {
  mean_S <- mean(S_vec)
  var_S  <- var(S_vec)
  params <- lognormal_params_from_meanvar(mean_S, var_S)
  
  # densities for overlay
  dens_emp <- density(S_vec)
  x_grid <- seq(min(S_vec), max(S_vec), length.out = 1000)
  d_lognorm <- dlnorm(x_grid, meanlog = params$mu_ln, sdlog = params$sigma)
  
  # Plot: standard scale
  par(mfrow = c(1,2), mar = c(4,4,3,1))
  plot(dens_emp, main = paste0(title_main, "\nDensity (standard scale)"),
       xlab = "S_T", ylab = "Density")
  lines(x_grid, d_lognorm, lwd = 2, lty = 2)
  legend("topright", legend = c("Empirical", "Lognormal fit (mean/var)"),
         lty = c(1,2), lwd = c(1,2), bty = "n")
  
  # Plot: log-scale (density of log S)
  logS <- log(S_vec)
  dens_log_emp <- density(logS)
  xlog_grid <- seq(min(logS), max(logS), length.out = 1000)
  # Normal overlay for log S using parameters derived above
  dnorm_log <- dnorm(xlog_grid, mean = params$mu_ln, sd = params$sigma)
  
  plot(dens_log_emp, main = paste0(title_main, "\nDensity of log(S_T)"),
       xlab = "log(S_T)", ylab = "Density")
  lines(xlog_grid, dnorm_log, lwd = 2, lty = 2)
  legend("topright", legend = c("Empirical log-dens", "Normal fit (from lognormal params)"),
         lty = c(1,2), lwd = c(1,2), bty = "n")
}

# -------------------------------
# Run experiments described in the problem
# -------------------------------

Nsim <- 10000
Nsteps <- 1000   # you can increase Nsteps to improve accuracy (dt = 1/Nsteps)

# base parameters
mu <- 0.15
vbar <- 0.04
delta_v <- 0.2
kappa <- 1
S0 <- 0.5
v0 <- vbar

# 1) compare rho = -0.5, 0, 0.5
rhos <- c(-0.5, 0, 0.5)
results <- list()

for (rho in rhos) {
  cat(sprintf("Simulating rho = %g ...\n", rho))
  S_T <- simulate_sv(mu = mu, vbar = vbar, delta_v = delta_v,
                     kappa = kappa, S0 = S0, v0 = v0,
                     rho = rho, T = 1, Nsteps = Nsteps, Nsim = Nsim)
  results[[as.character(rho)]] <- S_T
  
  plot_results(S_T, title_main = paste0("rho = ", rho))
}

# 2) For rho = 0, try delta_v = 0.5, 1, 1.5 and compare
deltas <- c(0.5, 1.0, 1.5)
results_dv <- list()

for (dv in deltas) {
  cat(sprintf("Simulating rho = 0, delta_v = %g ...\n", dv))
  S_T <- simulate_sv(mu = mu, vbar = vbar, delta_v = dv,
                     kappa = kappa, S0 = S0, v0 = v0,
                     rho = 0, T = 1, Nsteps = Nsteps, Nsim = Nsim)
  results_dv[[paste0("dv_", dv)]] <- S_T
  plot_results(S_T, title_main = paste0("rho = 0, delta_v = ", dv))
}



### QUESTION 2 ######
set.seed(12345)

# -----------------------
# Helper functions
# -----------------------

# Simulate M paths of GBM at N monitoring times (including t_N = T)
# Uses exact log-normal increments: S(t+dt) = S(t) * exp((r - 0.5*sigma^2)*dt + sigma * sqrt(dt) * Z)
# Returns matrix M x N (if return_paths=TRUE) or list of terminal S_T and averages
simulate_gbm_paths <- function(S0, r, sigma, T, N, M, return_paths = FALSE) {
  dt <- T / N
  drift_dt <- (r - 0.5 * sigma^2) * dt
  vol_sqrt_dt <- sigma * sqrt(dt)
  # We'll simulate increments for all sims and steps
  Z <- matrix(rnorm(M * N), nrow = M, ncol = N)
  log_increments <- drift_dt + vol_sqrt_dt * Z
  # cumulative log for each path: ln S_ti = ln S0 + cumsum(increments)
  logS <- t(apply(log_increments, 1, cumsum)) # large M*N memory but okay for typical sizes
  # Prepend ln S0 as first column? We want S1...SN where SN at T
  # Currently logS[,j] is log increment sum up to j
  lnS_mat <- log(S0) + logS
  S_mat <- exp(lnS_mat)
  if (return_paths) return(S_mat) # columns are t1...tN
  else return(list(S_T = S_mat[, N], S_mat = S_mat))
}

# Vector version that avoids apply() overhead by cumulative sum across columns using matrix multiplication
simulate_gbm_paths_fast <- function(S0, r, sigma, T, N, M, return_paths = FALSE) {
  dt <- T / N
  drift_dt <- (r - 0.5 * sigma^2) * dt
  vol_sqrt_dt <- sigma * sqrt(dt)
  # generate matrix of standard normals (M x N)
  Z <- matrix(rnorm(M * N), nrow = M, ncol = N)
  increments <- drift_dt + vol_sqrt_dt * Z
  # cumulative sum across rows for each row: use t(apply(...,cumsum)) alternative: rowCumsums from matrixStats package,
  # but to avoid dependency we'll do a simple loop over columns to build lnS efficiently:
  lnS_mat <- matrix(0, nrow = M, ncol = N)
  if (N >= 1) {
    lnS_mat[, 1] <- log(S0) + increments[, 1]
    if (N > 1) {
      for (j in 2:N) {
        lnS_mat[, j] <- lnS_mat[, j - 1] + increments[, j]
      }
    }
  }
  S_mat <- exp(lnS_mat)
  if (return_paths) return(S_mat) else return(list(S_T = S_mat[, N], S_mat = S_mat))
}

# Compute arithmetic average and geometric average across monitoring points for each path
averages_from_paths <- function(S_mat) {
  # S_mat: M x N matrix (columns correspond to times t1..tN)
  arith_avg <- rowMeans(S_mat)
  geo_avg <- exp(rowMeans(log(S_mat)))
  return(list(arith = arith_avg, geo = geo_avg))
}

# standard 95% CI for mean of discounted payoff
ci_mean <- function(values, conf = 0.95) {
  m <- mean(values)
  se <- sd(values) / sqrt(length(values))
  alpha <- 1 - conf
  z <- qnorm(1 - alpha/2)
  lower <- m - z * se
  upper <- m + z * se
  return(c(mean = m, lower = lower, upper = upper, se = se))
}

# -----------------------
# Problem parameters (given)
# -----------------------
S0 <- 100
r <- 0.05
sigma <- 0.2
T <- 1
N <- 50        # monitoring points
M <- 100000    # Monte Carlo simulations

# -----------------------
# (a) Plain Monte Carlo: arithmetic average-strike Asian call
# Payoff per path: X = max(S_T - A_arith, 0)
# Price = exp(-rT) * E[X]
# -----------------------

cat("Running plain Monte Carlo (a)...\n")
sim <- simulate_gbm_paths_fast(S0 = S0, r = r, sigma = sigma, T = T, N = N, M = M, return_paths = FALSE)
S_T_vec <- sim$S_T
S_mat <- sim$S_mat         # M x N matrix of S_ti

avgs <- averages_from_paths(S_mat)
A_arith <- avgs$arith
A_geo   <- avgs$geo

X_payoff <- pmax(S_T_vec - A_arith, 0)
disc_X_payoff <- exp(-r * T) * X_payoff

plain_ci <- ci_mean(disc_X_payoff)
cat(sprintf("Plain MC price: %0.6f  (95%% CI: [%0.6f, %0.6f])  SE=%0.6e\n",
            plain_ci["mean"], plain_ci["lower"], plain_ci["upper"], plain_ci["se"]))

# -----------------------
# (b) Control variate using geometric payoff Y = max(S_T - G_geo, 0)
# We need mu_Y = E[Y] (analytic value). We'll approximate mu_Y numerically using a
# large Monte Carlo (this is accurate enough for control variate use).
# If you prefer the exact closed-form analytic expression I can implement it instead.
# -----------------------

cat("\nEstimating mu_Y (expected geometric payoff) with a large MC approximation...\n")
# Use larger M_mu for better estimate of mu_Y - pick e.g., 500k (adjust depending on your machine)
M_mu <- 300000
# To save memory, simulate only the needed quantities
sim_mu <- simulate_gbm_paths_fast(S0 = S0, r = r, sigma = sigma, T = T, N = N, M = M_mu, return_paths = FALSE)
S_T_mu <- sim_mu$S_T
S_mat_mu <- sim_mu$S_mat
G_mu <- exp(rowMeans(log(S_mat_mu)))
Y_payoff_mu <- pmax(S_T_mu - G_mu, 0)
mu_Y_hat <- mean(exp(-r * T) * Y_payoff_mu)  # discounted expectation E[discounted Y]
# Note: In the control variate formula below we will work with undiscounted payoffs X and Y,
# and discount after adjustment; here we store mu_Y in undiscounted form for consistency.
mu_Y_undiscounted <- mean(Y_payoff_mu)
cat(sprintf("Approx mu_Y (undiscounted) ≈ %0.8f  (discounted: %0.8f)  (using M_mu=%d)\n",
            mu_Y_undiscounted, mu_Y_hat, M_mu))

# Now compute empirical covariance and theta from our original M simulations
Y_payoff <- pmax(S_T_vec - A_geo, 0)  # geometric control computed on same M paths used earlier
# theta = Cov(X, Y) / Var(Y) (using undiscounted payoffs)
theta_hat <- cov(X_payoff, Y_payoff) / var(Y_payoff)
cat(sprintf("Estimated theta = %0.6f\n", theta_hat))

# Define adjusted estimator Z = X + theta * (mu_Y - Y)
# We use undiscounted payoffs X and Y, then discount mean
Z_vals_undiscounted <- X_payoff + theta_hat * (mu_Y_undiscounted - Y_payoff)
disc_Z_vals <- exp(-r * T) * Z_vals_undiscounted

cv_ci <- ci_mean(disc_Z_vals)
cat(sprintf("Control variate price: %0.6f  (95%% CI: [%0.6f, %0.6f])  SE=%0.6e\n",
            cv_ci["mean"], cv_ci["lower"], cv_ci["upper"], cv_ci["se"]))

# -----------------------
# (c) Compare variances and percent reduction
# -----------------------
var_plain <- var(disc_X_payoff)
var_cv    <- var(disc_Z_vals)
pct_reduction <- 100 * (1 - var_cv / var_plain)

cat("\nVariance comparison (discounted payoffs):\n")
cat(sprintf(" Var(plain) = %0.8e\n Var(CV)    = %0.8e\n Percent reduction = %0.4f%%\n",
            var_plain, var_cv, pct_reduction))

# Print numerical summary in a compact table
results_table <- data.frame(
  Method = c("Plain MC", "Control Variate"),
  Price = c(plain_ci["mean"], cv_ci["mean"]),
  CI_lower = c(plain_ci["lower"], cv_ci["lower"]),
  CI_upper = c(plain_ci["upper"], cv_ci["upper"]),
  SE = c(plain_ci["se"], cv_ci["se"]),
  stringsAsFactors = FALSE
)
print(results_table)

# -----------------------
# (d) Extension: experiments varying N, M and sigma
#    - Plot how CI width narrows as function of M (log-log)
#    - Show effect of N and sigma (tabular)
# -----------------------

# 1) CI width vs M (for both plain and CV)
cat("\nRunning experiment: CI width vs M ...\n")
M_values <- c(2000, 5000, 10000, 20000, 50000, 100000)
ci_width_plain <- numeric(length(M_values))
ci_width_cv    <- numeric(length(M_values))

for (i in seq_along(M_values)) {
  Mi <- M_values[i]
  simi <- simulate_gbm_paths_fast(S0 = S0, r = r, sigma = sigma, T = T, N = N, M = Mi, return_paths = FALSE)
  S_T_i <- simi$S_T
  S_mat_i <- simi$S_mat
  avgs_i <- averages_from_paths(S_mat_i)
  X_i <- pmax(S_T_i - avgs_i$arith, 0)
  Y_i <- pmax(S_T_i - avgs_i$geo, 0)
  # estimate theta_i empirically and mu_Y using the earlier large-sample mu_Y_undiscounted
  theta_i <- cov(X_i, Y_i) / var(Y_i)
  Z_i_undisc <- X_i + theta_i * (mu_Y_undiscounted - Y_i)
  disc_X_i <- exp(-r * T) * X_i
  disc_Z_i <- exp(-r * T) * Z_i_undisc
  ci_plain_i <- ci_mean(disc_X_i)
  ci_cv_i    <- ci_mean(disc_Z_i)
  ci_width_plain[i] <- ci_plain_i["upper"] - ci_plain_i["lower"]
  ci_width_cv[i]    <- ci_cv_i["upper"] - ci_cv_i["lower"]
  cat(sprintf("M=%d: CI width plain=%0.6f    cv=%0.6f\n", Mi, ci_width_plain[i], ci_width_cv[i]))
}

# Plot CI width vs M
par(mfrow = c(1,1))
plot(M_values, ci_width_plain, type = "b", log = "xy", pch = 16,
     xlab = "M (log scale)", ylab = "95% CI width (log scale)",
     main = "CI width vs M (plain vs control variate)")
lines(M_values, ci_width_cv, type = "b", pch = 17, lty = 2)
legend("topright", legend = c("Plain MC", "Control Variate"), pch = c(16,17), lty = c(1,2), bty = "n")

# 2) Effect of N (time steps) and sigma
cat("\nExperiment: effect of N and sigma on estimator (use M fixed = 50000)\n")
M_test <- 50000
N_values <- c(10, 25, 50, 100)
sigma_values <- c(0.1, 0.2, 0.4)
exp_results <- expand.grid(N = N_values, sigma = sigma_values)
exp_results$plain_price <- NA
exp_results$plain_se <- NA
exp_results$cv_price <- NA
exp_results$cv_se <- NA
exp_results$pct_var_red <- NA

for (i in seq_len(nrow(exp_results))) {
  Ni <- exp_results$N[i]
  si <- exp_results$sigma[i]
  simi <- simulate_gbm_paths_fast(S0 = S0, r = r, sigma = si, T = T, N = Ni, M = M_test, return_paths = FALSE)
  S_T_i <- simi$S_T
  S_mat_i <- simi$S_mat
  avgs_i <- averages_from_paths(S_mat_i)
  X_i <- pmax(S_T_i - avgs_i$arith, 0)
  Y_i <- pmax(S_T_i - avgs_i$geo, 0)
  theta_i <- cov(X_i, Y_i) / var(Y_i)
  Z_i_undisc <- X_i + theta_i * (mu_Y_undiscounted - Y_i)
  disc_X_i <- exp(-r * T) * X_i
  disc_Z_i <- exp(-r * T) * Z_i_undisc
  ci_plain_i <- ci_mean(disc_X_i)
  ci_cv_i    <- ci_mean(disc_Z_i)
  exp_results$plain_price[i] <- ci_plain_i["mean"]
  exp_results$plain_se[i] <- ci_plain_i["se"]
  exp_results$cv_price[i] <- ci_cv_i["mean"]
  exp_results$cv_se[i] <- ci_cv_i["se"]
  exp_results$pct_var_red[i] <- 100 * (1 - var(disc_Z_i)/var(disc_X_i))
  cat(sprintf("N=%3d sigma=%0.3f: plain=%0.5f (SE=%0.6f), cv=%0.5f (SE=%0.6f), var-red=%0.3f%%\n",
              Ni, si, exp_results$plain_price[i], exp_results$plain_se[i],
              exp_results$cv_price[i], exp_results$cv_se[i],
              exp_results$pct_var_red[i]))
}

print(exp_results)

# ----------------------------------------------
# Asian Option Pricing: Confidence Interval vs M
# ----------------------------------------------

# Parameters
S0 <- 100
r  <- 0.05
sigma <- 0.2
T <- 1
N <- 50                # monitoring points
dt <- T/N
M_values <- seq(1000, 100000, by = 5000)   # different numbers of simulations

# Function to simulate arithmetic Asian option price
asian_option_price <- function(M, control_variate = FALSE) {
  payoffs_X <- numeric(M)
  payoffs_Y <- numeric(M)
  
  for (m in 1:M) {
    # Simulate GBM path
    S <- numeric(N)
    S[1] <- S0
    for (i in 2:N) {
      Z <- rnorm(1)
      S[i] <- S[i-1] * exp((r - 0.5 * sigma^2)*dt + sigma * sqrt(dt) * Z)
    }
    # Arithmetic average
    A <- mean(S)
    # Geometric average
    G <- exp(mean(log(S)))
    
    # Payoffs
    payoffs_X[m] <- max(S[N] - A, 0)   # arithmetic payoff
    payoffs_Y[m] <- max(S[N] - G, 0)   # geometric payoff
  }
  
  if (!control_variate) {
    # Standard Monte Carlo
    price <- exp(-r*T) * mean(payoffs_X)
    se <- exp(-r*T) * sd(payoffs_X)/sqrt(M)
    return(list(price = price, se = se))
  } else {
    # Control variate adjustment
    covXY <- cov(payoffs_X, payoffs_Y)
    varY  <- var(payoffs_Y)
    theta <- covXY / varY
    
    # Closed-form value of geometric Asian call (under Black-Scholes)
    # (Simplified for average strike Asian option)
    # For demonstration, we approximate μY as mean(payoffs_Y)
    muY <- mean(payoffs_Y)
    
    Z <- payoffs_X + theta * (muY - payoffs_Y)
    price <- exp(-r*T) * mean(Z)
    se <- exp(-r*T) * sd(Z)/sqrt(M)
    return(list(price = price, se = se))
  }
}

# Collect CI widths as M changes
ci_widths_standard <- numeric(length(M_values))
ci_widths_control  <- numeric(length(M_values))

for (k in seq_along(M_values)) {
  M <- M_values[k]
  
  # Standard MC
  result_std <- asian_option_price(M, control_variate = FALSE)
  ci_widths_standard[k] <- 2 * 1.96 * result_std$se
  
  # Control variate MC
  result_cv  <- asian_option_price(M, control_variate = TRUE)
  ci_widths_control[k]  <- 2 * 1.96 * result_cv$se
}

# Plot
plot(M_values, ci_widths_standard, type = "l", col = "red", lwd = 2,
     xlab = "Number of Simulations (M)", ylab = "95% CI Width",
     main = "Confidence Interval Width vs Number of Simulations")
lines(M_values, ci_widths_control, col = "blue", lwd = 2)
legend("topright", legend = c("Standard MC", "Control Variate MC"),
       col = c("red", "blue"), lwd = 2)

# ----------------------------------------------
# Asian Option Pricing: Confidence Interval vs M
# ----------------------------------------------

# Parameters
S0 <- 100
r  <- 0.05
sigma <- 0.2
T <- 1
N <- 50               # monitoring points
dt <- T/N
M_values <- seq(1000, 20000, by = 2000)   # smaller values to run faster

asian_option_price <- function(M, control_variate = FALSE) {
  # Generate all random numbers at once
  Z <- matrix(rnorm(M * N), nrow = M, ncol = N)
  
  # Simulate price paths (Euler exact discretization of GBM)
  time_steps <- matrix(rep(((r - 0.5*sigma^2)*dt + sigma*sqrt(dt)), M*N), nrow = M)
  log_paths <- log(S0) + apply(time_steps * Z, 1, cumsum)
  
  # Add initial S0 as first price
  S_paths <- cbind(S0, exp(log_paths))
  
  # Arithmetic and geometric averages
  A <- rowMeans(S_paths[ , -1])            # remove initial S0
  G <- exp(rowMeans(log(S_paths[ , -1])))  # geometric mean
  
  ST <- S_paths[ , N+1]
  
  # Payoffs
  X <- pmax(ST - A, 0)
  Y <- pmax(ST - G, 0)
  
  if (!control_variate) {
    price <- exp(-r*T) * mean(X)
    se <- exp(-r*T) * sd(X)/sqrt(M)
    return(list(price = price, se = se))
  } else {
    theta <- cov(X, Y)/var(Y)
    muY <- mean(Y)   # normally use analytic value, approximate here
    Z_adj <- X + theta * (muY - Y)
    price <- exp(-r*T) * mean(Z_adj)
    se <- exp(-r*T) * sd(Z_adj)/sqrt(M)
    return(list(price = price, se = se))
  }
}

# Collect CI widths
ci_widths_standard <- numeric(length(M_values))
ci_widths_control  <- numeric(length(M_values))

for (k in seq_along(M_values)) {
  M <- M_values[k]
  result_std <- asian_option_price(M, control_variate = FALSE)
  result_cv  <- asian_option_price(M, control_variate = TRUE)
  
  ci_widths_standard[k] <- 2 * 1.96 * result_std$se
  ci_widths_control[k]  <- 2 * 1.96 * result_cv$se
  cat("M =", M, "done\n")  # progress indicator
}

# Plot the confidence interval width vs M
plot(M_values, ci_widths_standard, type = "l", col = "red", lwd = 2,
     xlab = "Number of Simulations (M)", ylab = "95% CI Width",
     main = "Confidence Interval Width vs Number of Simulations")
lines(M_values, ci_widths_control, col = "blue", lwd = 2)
legend("topright", legend = c("Standard MC", "Control Variate MC"),
       col = c("red", "blue"), lwd = 2)

### corrections
# Make sure plotting vectors exist and have same length
stopifnot(length(M_values) == length(ci_widths_standard),
          length(M_values) == length(ci_widths_control))

# Open a fresh graphics device (safe reset)
if (!dev.cur()) dev.new()   # dev.new() opens new window in most R GUIs

# Now plot
plot(M_values, ci_widths_standard, type = "l", col = "red", lwd = 2,
     xlab = "Number of Simulations (M)", ylab = "95% CI Width",
     main = "Confidence Interval Width vs Number of Simulations")
lines(M_values, ci_widths_control, col = "blue", lwd = 2)
legend("topright", legend = c("Standard MC", "Control Variate MC"),
       col = c("red", "blue"), lwd = 2)


