# =============================================================
# QUESTION 1: Monte Carlo Pricing of a European Call Option (GBM)
# =============================================================

# -------------------------------
# Parameters
# -------------------------------
S0   <- 100      # Initial stock price
K    <- 100      # Strike price (E)
r    <- 0.05     # Risk-free rate (5% p.a.)
sigma<- 0.20     # Volatility (20% p.a.)
Texp <- 0.5      # Maturity in years (6 months)

# Monte Carlo controls
M_vec   <- c(1e3, 5e3, 1e4, 5e4)   # Path counts to test
N_steps <- 252 * Texp              # Steps for Euler scheme
set.seed(123)

# -------------------------------
# Black–Scholes closed-form formula
# -------------------------------
bs_call <- function(S0, K, r, sigma, T){
  d1 <- (log(S0/K) + (r + 0.5*sigma^2)*T) / (sigma*sqrt(T))
  d2 <- d1 - sigma*sqrt(T)
  C  <- S0*pnorm(d1) - K*exp(-r*T)*pnorm(d2)
  return(C)
}

bs_price <- bs_call(S0, K, r, sigma, Texp)
cat(sprintf("Black–Scholes call price: %.6f\n", bs_price))

# -------------------------------
# (a) Euler–Maruyama path simulator
# -------------------------------
sim_paths_euler <- function(S0, r, sigma, T, N, M){
  dt <- T/N
  S <- matrix(NA_real_, nrow = N+1, ncol = M)
  S[1,] <- S0
  for (t in 2:(N+1)){
    Z <- rnorm(M)
    S[t,] <- S[t-1,] * (1 + r*dt + sigma*sqrt(dt)*Z)
  }
  return(S)
}

# -------------------------------
# (c) Explicit GBM simulator
# -------------------------------
sim_ST_explicit <- function(S0, r, sigma, T, M){
  Z <- rnorm(M)
  ST <- S0 * exp((r - 0.5*sigma^2)*T + sigma*sqrt(T)*Z)
  return(ST)
}

# -------------------------------
# Payoff + Pricing helpers
# -------------------------------
mc_price_from_ST <- function(ST, K, r, T){
  payoff <- pmax(ST - K, 0)
  exp(-r*T) * mean(payoff)
}

mc_se_from_ST <- function(ST, K, r, T){
  payoff <- pmax(ST - K, 0)
  disc_payoff <- exp(-r*T) * payoff
  sd(disc_payoff)/sqrt(length(disc_payoff))
}

# -------------------------------
# Run Euler and Explicit schemes
# -------------------------------
run_euler_once <- function(M){
  paths <- sim_paths_euler(S0, r, sigma, Texp, N_steps, M)
  ST    <- paths[nrow(paths),]
  price <- mc_price_from_ST(ST, K, r, Texp)
  se    <- mc_se_from_ST(ST, K, r, Texp)
  c(price = price, se = se)
}

run_explicit_once <- function(M){
  ST <- sim_ST_explicit(S0, r, sigma, Texp, M)
  price <- mc_price_from_ST(ST, K, r, Texp)
  se    <- mc_se_from_ST(ST, K, r, Texp)
  c(price = price, se = se)
}

# -------------------------------
# (b) Graphical comparison vs Black–Scholes
# -------------------------------
res <- lapply(M_vec, function(M){
  eul   <- run_euler_once(M)
  expl  <- run_explicit_once(M)
  data.frame(M = M,
             scheme = c("Euler", "Explicit"),
             mc_price = c(eul["price"], expl["price"]),
             mc_se    = c(eul["se"],    expl["se"]))
})
res <- do.call(rbind, res)
print(res)

res$lower <- res$mc_price - 1.96*res$mc_se
res$upper <- res$mc_price + 1.96*res$mc_se

plot(range(res$M), range(c(res$lower, res$upper, bs_price)),
     xlab = "Number of paths (M)", ylab = "Call price", type = "n", log = "x")
abline(h = bs_price, lty = 2)
for (sch in unique(res$scheme)){
  idx <- which(res$scheme == sch)
  segments(x0 = res$M[idx], y0 = res$lower[idx], y1 = res$upper[idx])
  points(res$M[idx], res$mc_price[idx], pch = ifelse(sch=="Euler", 16, 17))
}
legend("topright", legend = c("Black–Scholes","Euler MC","Explicit MC"),
       lty = c(2, NA, NA), pch = c(NA,16,17), bty = "n")

# =============================================================
# QUESTION 2: Generalized Black–Scholes PDE under Stochastic Volatility
# =============================================================
# Simulate:
# dS = r S dt + sqrt(v) S dZ
# dv = kappa (theta - v) dt + gamma sqrt(v) dW
# Cov(dZ, dW) = rho dt
# Price: European call payoff (S_T - K)+

set.seed(123)

# ---------------------------
# Parameters (edit as needed)
# ---------------------------
S0    <- 100    # initial price
K     <- 100    # strike
r     <- 0.05   # risk-free rate (use r for risk-neutral drift)
kappa <- 2.0    # mean reversion rate
theta <- 0.04   # long-term variance
gamma <- 0.5    # vol-of-vol
rho   <- -0.7   # correlation between Z and W
v0    <- 0.04   # initial variance
Texp  <- 0.5    # maturity (years)
M     <- 20000  # number of MC paths
N     <- 252    # time steps (e.g., daily over 1 year; here adjust by Texp)
dt    <- Texp / N

# ---------------------------
# Helper: simulate M paths
# using full-truncation Euler for v
# ---------------------------
sim_heston_paths <- function(S0, v0, r, kappa, theta, gamma, rho, T, N, M){
  dt <- T / N
  S <- matrix(0, nrow = N+1, ncol = M)
  v <- matrix(0, nrow = N+1, ncol = M)
  S[1,] <- S0
  v[1,] <- v0
  
  # Cholesky: correlate normals: Z = rho * W + sqrt(1-rho^2) * U
  for (t in 2:(N+1)){
    # generate independent normals
    Winc <- rnorm(M, mean=0, sd=sqrt(dt))
    Uinc <- rnorm(M, mean=0, sd=sqrt(dt))
    Zinc <- rho * Winc + sqrt(1 - rho^2) * Uinc
    
    # full-truncation Euler for variance:
    vt_prev <- pmax(v[t-1,], 0)
    dv <- kappa * (theta - vt_prev) * dt + gamma * sqrt(pmax(vt_prev, 0)) * Winc
    vt_new <- vt_prev + dv
    # enforce non-negativity (full truncation)
    vt_new <- pmax(vt_new, 0)
    
    # asset S path Euler step (using sqrt(v_prev) for diffusion coefficient)
    S_prev <- S[t-1,]
    S[t,] <- S_prev * (1 + r * dt + sqrt(pmax(vt_prev, 0)) * Zinc)
    
    v[t,] <- vt_new
  }
  
  list(S = S, v = v)
}

# ---------------------------
# Monte Carlo pricer: run simulation, compute discounted payoff
# ---------------------------
price_heston_mc <- function(M_sim = M){
  out <- sim_heston_paths(S0, v0, r, kappa, theta, gamma, rho, Texp, N, M_sim)
  ST <- out$S[nrow(out$S), ]
  payoff <- pmax(ST - K, 0)
  disc_payoff <- exp(-r * Texp) * payoff
  price <- mean(disc_payoff)
  se <- sd(disc_payoff) / sqrt(length(disc_payoff))
  list(price = price, se = se, ST = ST)
}

# ---------------------------
# Run and report
# ---------------------------
res <- price_heston_mc(M)
cat(sprintf("Heston-style MC price: %.6f\nSE: %.6f\n", res$price, res$se))

# quick diagnostics: histogram of terminal S
hist(res$ST, breaks=60, main="Histogram of S_T (Heston MC)", xlab="S_T")