library(ggplot2)
library(gridExtra)
library(moments)
library(reshape2)

# PART 1: STOCHASTIC VOLATILITY SIMULATION (HESTON MODEL)

# Function to simulate Heston model using Milstein scheme
simulate_heston <- function(S0, v0, mu, kappa, theta, sigma_v, rho, T, dt, n_sim) {
  n_steps <- ceiling(T / dt)
  
  # Initialize arrays
  S_matrix <- matrix(0, nrow = n_sim, ncol = n_steps + 1)
  v_matrix <- matrix(0, nrow = n_sim, ncol = n_steps + 1)
  
  S_matrix[, 1] <- S0
  v_matrix[, 1] <- v0
  
  # Cholesky decomposition for correlated Brownian motions
  L <- matrix(c(1, 0, rho, sqrt(1 - rho^2)), nrow = 2, byrow = TRUE)
  
  for (i in 1:n_steps) {
    # Generate independent normal random variables
    Z <- matrix(rnorm(2 * n_sim), nrow = n_sim, ncol = 2)
    
    # Transform to correlated Brownian increments
    dW <- Z %*% L * sqrt(dt)
    dW1 <- dW[, 1]
    dW2 <- dW[, 2]
    
    # Current values
    S_curr <- S_matrix[, i]
    v_curr <- v_matrix[, i]
    
    # Milstein scheme for S
    S_next <- S_curr + mu * S_curr * dt + sqrt(v_curr) * S_curr * dW1 +
      0.5 * S_curr * v_curr * (dW1^2 - dt)
    
    # Milstein scheme for v with positivity constraint
    v_next <- v_curr + kappa * (theta - v_curr) * dt + 
      sigma_v * sqrt(pmax(v_curr, 0)) * (rho * dW1 + sqrt(1 - rho^2) * dW2) +
      0.25 * sigma_v^2 * (dW1^2 + dW2^2 - 2*dt)
    
    # Ensure variance stays positive
    v_next <- pmax(v_next, 1e-6)
    
    S_matrix[, i + 1] <- S_next
    v_matrix[, i + 1] <- v_next
  }
  
  return(list(S = S_matrix, v = v_matrix))
}

# Function to fit log-normal distribution
fit_lognormal <- function(data) {
  mean_data <- mean(data)
  var_data <- var(data)
  
  sigma_sq <- log(1 + var_data / mean_data^2)
  mu <- log(mean_data) - 0.5 * sigma_sq
  
  return(list(mu = mu, sigma = sqrt(sigma_sq)))
}

# Function to create comparison plots
create_plots <- function(S_final, rho_val, v0_val = NULL, sigma_v_val = NULL) {
  # Fit log-normal distribution
  ln_params <- fit_lognormal(S_final)
  x_range <- seq(min(S_final), max(S_final), length.out = 1000)
  ln_density <- dlnorm(x_range, ln_params$mu, ln_params$sigma)
  
  # Create data frame for plotting
  plot_data <- data.frame(
    S = S_final,
    x_range = x_range,
    ln_density = ln_density
  )
  
  # Create title based on parameters
  if (!is.null(sigma_v_val)) {
    title_base <- paste("σ_v =", sigma_v_val)
  } else if (!is.null(v0_val)) {
    title_base <- paste("v0 =", v0_val)
  } else {
    title_base <- paste("ρ =", rho_val)
  }
  
  # Regular scale plot
  p1 <- ggplot(plot_data, aes(x = S)) +
    geom_histogram(aes(y = ..density..), bins = 50, alpha = 0.6, fill = "lightblue") +
    geom_line(aes(x = x_range, y = ln_density), color = "red", size = 1) +
    labs(title = paste("Distribution of S(T) -", title_base),
         x = "S(T)", y = "Density") +
    theme_minimal()
  
  # Log scale plot
  p2 <- ggplot(plot_data, aes(x = S)) +
    geom_histogram(aes(y = ..density..), bins = 50, alpha = 0.6, fill = "lightblue") +
    geom_line(aes(x = x_range, y = ln_density), color = "red", size = 1) +
    scale_y_log10() +
    labs(title = paste("Log Scale -", title_base),
         x = "S(T)", y = "Density (log scale)") +
    theme_minimal()
  
  return(list(regular = p1, log_scale = p2))
}

# Main simulation parameters for Heston model
S0 <- 0.5
v0 <- 1.0
mu <- 1.0
kappa <- 0.15
theta <- 0.04
sigma_v <- 0.2
T <- 1
n_sim <- 10000
dt <- 1/500  # Good step size from experimentation

# Experiment 1: Different correlation values
rhos <- c(0.5, 0, -0.5)
results_rho <- list()

for (rho in rhos) {
  cat("Simulating for rho =", rho, "\n")
  result <- simulate_heston(S0, v0, mu, kappa, theta, sigma_v, rho, T, dt, n_sim)
  results_rho[[as.character(rho)]] <- result$S[, ncol(result$S)]
}

# Create plots for different rho values
plots_rho <- list()
for (rho in rhos) {
  plots_rho[[as.character(rho)]] <- create_plots(results_rho[[as.character(rho)]], rho)
}

# Arrange plots in grid
grid_rho_reg <- grid.arrange(
  plots_rho[["0.5"]]$regular,
  plots_rho[["0"]]$regular,
  plots_rho[["-0.5"]]$regular,
  ncol = 3
)

grid_rho_log <- grid.arrange(
  plots_rho[["0.5"]]$log_scale,
  plots_rho[["0"]]$log_scale,
  plots_rho[["-0.5"]]$log_scale,
  ncol = 3
)

# Experiment 2: Different initial variance values with rho = 0
v0_vals <- c(0.5, 1.0, 1.5)
results_v0 <- list()

for (v0_val in v0_vals) {
  cat("Simulating for v0 =", v0_val, "\n")
  result <- simulate_heston(S0, v0_val, mu, kappa, theta, sigma_v, 0, T, dt, n_sim)
  results_v0[[as.character(v0_val)]] <- result$S[, ncol(result$S)]
}

# Create plots for different v0 values
plots_v0 <- list()
for (v0_val in v0_vals) {
  plots_v0[[as.character(v0_val)]] <- create_plots(
    results_v0[[as.character(v0_val)]], 0, v0_val = v0_val
  )
}

# Arrange plots in grid
grid_v0_reg <- grid.arrange(
  plots_v0[["0.5"]]$regular,
  plots_v0[["1"]]$regular,
  plots_v0[["1.5"]]$regular,
  ncol = 3
)

grid_v0_log <- grid.arrange(
  plots_v0[["0.5"]]$log_scale,
  plots_v0[["1"]]$log_scale,
  plots_v0[["1.5"]]$log_scale,
  ncol = 3
)

# Print summary statistics
cat("\n=== Summary Statistics for Different Rho Values ===\n")
for (rho in rhos) {
  S_final <- results_rho[[as.character(rho)]]
  cat(sprintf("Rho = %4.1f: Mean = %.4f, SD = %.4f, Skewness = %.4f, Kurtosis = %.4f\n",
              rho, mean(S_final), sd(S_final), skewness(S_final), kurtosis(S_final)))
}

cat("\n=== Summary Statistics for Different v0 Values (rho=0) ===\n")
for (v0_val in v0_vals) {
  S_final <- results_v0[[as.character(v0_val)]]
  cat(sprintf("v0 = %3.1f: Mean = %.4f, SD = %.4f, Skewness = %.4f, Kurtosis = %.4f\n",
              v0_val, mean(S_final), sd(S_final), skewness(S_final), kurtosis(S_final)))
}


# PART 2: ASIAN OPTION PRICING WITH MONTE CARLO


# Set parameters for Asian option
S0 <- 100
r <- 0.05
sigma <- 0.2
T <- 1
N <- 50  # Number of monitoring points
M <- 100000  # Number of Monte Carlo simulations

# Time grid
dt <- T / N

# Function to simulate GBM paths using Euler discretization
simulate_gbm <- function(S0, r, sigma, T, N, M) {
  dt <- T / N
  paths <- matrix(0, nrow = M, ncol = N + 1)
  paths[, 1] <- S0
  
  # Generate random numbers
  Z <- matrix(rnorm(M * N), nrow = M, ncol = N)
  
  # Simulate paths
  for (j in 1:N) {
    paths[, j + 1] <- paths[, j] * (1 + r * dt + sigma * sqrt(dt) * Z[, j])
  }
  
  return(paths)
}

# Function to calculate Asian option price with confidence interval
calculate_asian_option <- function(paths, r, T) {
  # Calculate arithmetic average for each path (excluding initial price)
  S_avg <- apply(paths[, -1], 1, mean)
  
  # Calculate terminal price
  S_T <- paths[, ncol(paths)]
  
  # Calculate payoffs
  payoffs <- pmax(S_T - S_avg, 0)
  
  # Discount payoffs
  discounted_payoffs <- payoffs * exp(-r * T)
  
  # Calculate option price estimate
  option_price <- mean(discounted_payoffs)
  
  # Calculate standard error and confidence interval
  se <- sd(discounted_payoffs) / sqrt(length(discounted_payoffs))
  ci_lower <- option_price - 1.96 * se
  ci_upper <- option_price + 1.96 * se
  
  return(list(
    price = option_price,
    se = se,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    payoffs = payoffs  # undiscounted
  ))
}

# Main simulation for Asian option
set.seed(123)

cat("Simulating GBM paths for Asian option...\n")
gbm_paths <- simulate_gbm(S0, r, sigma, T, N, M)

cat("Calculating Asian option price...\n")
result <- calculate_asian_option(gbm_paths, r, T)

# Display results
cat("\n=== EUROPEAN AVERAGE STRIKE ASIAN CALL OPTION ===\n")
cat("Parameters:\n")
cat(sprintf("S0 = %.2f\n", S0))
cat(sprintf("r = %.2f\n", r))
cat(sprintf("σ = %.2f\n", sigma))
cat(sprintf("T = %.2f\n", T))
cat(sprintf("N = %d monitoring points\n", N))
cat(sprintf("M = %d simulations\n", M))
cat("\nResults:\n")
cat(sprintf("Estimated option price: %.4f\n", result$price))
cat(sprintf("Standard error: %.6f\n", result$se))
cat(sprintf("95%% Confidence interval: [%.4f, %.4f]\n", result$ci_lower, result$ci_upper))

# Additional statistics
cat("\nAdditional Statistics:\n")
cat(sprintf("Mean payoff: %.4f\n", mean(result$payoffs)))
cat(sprintf("Payoff standard deviation: %.4f\n", sd(result$payoffs)))
cat(sprintf("Probability of positive payoff: %.2f%%\n", mean(result$payoffs > 0) * 100))


# PART 3: CONTROL VARIATE METHOD FOR VARIANCE REDUCTION


# Closed-form solution for geometric average strike Asian option
geometric_asian_price <- function(S0, r, sigma, T, N) {
  # This is an approximation - in practice, use the exact closed-form formula
  # For geometric average options, there is an analytical solution
  adj_sigma <- sigma * sqrt((2*N + 1) / (6*(N + 1)))
  adj_drift <- (r - 0.5*sigma^2) * (N + 1)/(2*N) + 0.5*adj_sigma^2
  
  d1 <- (log(S0/S0) + (adj_drift + 0.5*adj_sigma^2)*T) / (adj_sigma*sqrt(T))
  d2 <- d1 - adj_sigma*sqrt(T)
  
  price <- S0 * (exp(-r*T)*pnorm(d1) - exp(-adj_drift*T)*pnorm(d2))
  return(price)
}

# Function to calculate Asian option price with control variate
calculate_asian_option_cv <- function(paths, r, T, analytic_geom_price) {
  # Calculate arithmetic average for each path
  S_avg_arithmetic <- apply(paths[, -1], 1, mean)
  
  # Calculate geometric average for each path
  S_avg_geometric <- apply(paths[, -1], 1, function(x) exp(mean(log(x))))
  
  # Calculate terminal price
  S_T <- paths[, ncol(paths)]
  
  # Arithmetic payoffs (X)
  X <- pmax(S_T - S_avg_arithmetic, 0)
  
  # Geometric payoffs (Y)
  Y <- pmax(S_T - S_avg_geometric, 0)
  
  # Calculate optimal theta
  cov_XY <- cov(X, Y)
  var_Y <- var(Y)
  theta <- cov_XY / var_Y
  
  # Apply control variate
  Z <- X + theta * (analytic_geom_price - Y)
  
  # Discount payoffs
  discounted_Z <- Z * exp(-r * T)
  
  # Calculate option price estimate
  option_price <- mean(discounted_Z)
  
  # Calculate standard error and confidence interval
  se <- sd(discounted_Z) / sqrt(length(discounted_Z))
  ci_lower <- option_price - 1.96 * se
  ci_upper <- option_price + 1.96 * se
  
  # Also calculate regular Monte Carlo estimate for comparison
  regular_price <- mean(X * exp(-r * T))
  regular_se <- sd(X * exp(-r * T)) / sqrt(length(X))
  
  # Calculate variance reduction
  variance_reduction <- (var(X * exp(-r * T)) - var(discounted_Z)) / var(X * exp(-r * T)) * 100
  
  return(list(
    price = option_price,
    se = se,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    theta = theta,
    regular_price = regular_price,
    regular_se = regular_se,
    variance_reduction = variance_reduction,
    Z = discounted_Z
  ))
}

# Calculate analytic price for geometric Asian option
analytic_geom_price <- geometric_asian_price(S0, r, sigma, T, N)

cat("Calculating Asian option price with control variate...\n")
result_cv <- calculate_asian_option_cv(gbm_paths, r, T, analytic_geom_price)

# Display control variate results
cat("\n=== CONTROL VARIATE RESULTS ===\n")
cat(sprintf("Analytic geometric option price: %.6f\n", analytic_geom_price))
cat(sprintf("Optimal theta (θ): %.6f\n", result_cv$theta))
cat(sprintf("Control variate estimate: %.6f\n", result_cv$price))
cat(sprintf("Standard error: %.6f\n", result_cv$se))
cat(sprintf("95%% Confidence interval: [%.6f, %.6f]\n", result_cv$ci_lower, result_cv$ci_upper))
cat(sprintf("Variance reduction: %.2f%%\n", result_cv$variance_reduction))

cat("\n=== COMPARISON WITH REGULAR MONTE CARLO ===\n")
cat(sprintf("Regular MC estimate: %.6f\n", result_cv$regular_price))
cat(sprintf("Regular MC standard error: %.6f\n", result_cv$regular_se))
cat(sprintf("Improvement factor: %.2f\n", result_cv$regular_se / result_cv$se))


# PART 4: VISUALIZATION AND ANALYSIS


# Create comparison plots for control variate method
payoff_data <- data.frame(
  Regular = result$payoffs * exp(-r * T),
  ControlVariate = result_cv$Z
)

p1 <- ggplot(payoff_data, aes(x = Regular)) +
  geom_histogram(bins = 50, fill = "lightblue", alpha = 0.7) +
  labs(title = "Regular Monte Carlo Payoffs",
       x = "Discounted Payoff", y = "Frequency") +
  theme_minimal()

p2 <- ggplot(payoff_data, aes(x = ControlVariate)) +
  geom_histogram(bins = 50, fill = "lightgreen", alpha = 0.7) +
  labs(title = "Control Variate Payoffs",
       x = "Discounted Payoff", y = "Frequency") +
  theme_minimal()

grid.arrange(p1, p2, ncol = 2)

# Convergence analysis
batch_sizes <- c(1000, 5000, 10000, 50000, M)
convergence <- data.frame()

for (batch_size in batch_sizes) {
  if (batch_size <= M) {
    # Regular MC
    subset_regular <- payoff_data$Regular[1:batch_size]
    price_regular <- mean(subset_regular)
    se_regular <- sd(subset_regular) / sqrt(batch_size)
    
    # Control variate
    subset_cv <- payoff_data$ControlVariate[1:batch_size]
    price_cv <- mean(subset_cv)
    se_cv <- sd(subset_cv) / sqrt(batch_size)
    
    convergence <- rbind(convergence, data.frame(
      simulations = batch_size,
      price_regular = price_regular,
      se_regular = se_regular,
      price_cv = price_cv,
      se_cv = se_cv
    ))
  }
}

# Plot convergence comparison
p3 <- ggplot(convergence, aes(x = simulations)) +
  geom_line(aes(y = price_regular, color = "Regular MC"), size = 1) +
  geom_ribbon(aes(ymin = price_regular - 1.96 * se_regular, 
                  ymax = price_regular + 1.96 * se_regular), 
              fill = "blue", alpha = 0.2) +
  geom_line(aes(y = price_cv, color = "Control Variate"), size = 1) +
  geom_ribbon(aes(ymin = price_cv - 1.96 * se_cv, 
                  ymax = price_cv + 1.96 * se_cv), 
              fill = "red", alpha = 0.2) +
  scale_color_manual(values = c("Regular MC" = "blue", "Control Variate" = "red")) +
  labs(title = "Convergence Comparison",
       x = "Number of Simulations",
       y = "Estimated Price",
       color = "Method") +
  theme_minimal() +
  scale_x_log10() +
  theme(legend.position = "bottom")

print(p3)

# Plot standard error comparison
p4 <- ggplot(convergence, aes(x = simulations)) +
  geom_line(aes(y = se_regular, color = "Regular MC"), size = 1) +
  geom_line(aes(y = se_cv, color = "Control Variate"), size = 1) +
  scale_color_manual(values = c("Regular MC" = "blue", "Control Variate" = "red")) +
  labs(title = "Standard Error Comparison",
       x = "Number of Simulations",
       y = "Standard Error",
       color = "Method") +
  theme_minimal() +
  scale_x_log10() +
  scale_y_log10() +
  theme(legend.position = "bottom")

print(p4)

# Final results summary
cat("\n=== FINAL RESULTS SUMMARY ===\n")
cat("Method                 | Price Estimate | Standard Error | 95% CI Range\n")
cat("-----------------------|----------------|----------------|-------------\n")
cat(sprintf("Regular MC           | %12.6f  | %12.6f  | [%.6f, %.6f]\n",
            result_cv$regular_price, result_cv$regular_se,
            result_cv$regular_price - 1.96 * result_cv$regular_se,
            result_cv$regular_price + 1.96 * result_cv$regular_se))
cat(sprintf("Control Variate      | %12.6f  | %12.6f  | [%.6f, %.6f]\n",
            result_cv$price, result_cv$se,
            result_cv$ci_lower, result_cv$ci_upper))
cat(sprintf("Variance Reduction   | %12.2f%%  |                |\n", 
            result_cv$variance_reduction))