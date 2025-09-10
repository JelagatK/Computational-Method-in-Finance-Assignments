library(ggplot2)

library(dplyr)

# Set parameters
r <- 0.05       # Risk-free rate
sigma <- 0.20   # Volatility
S0 <- 100       # Initial stock price
K <- 100        # Strike price
T <- 0.5        # Time to maturity (years)
M <- 100000     # Number of Monte Carlo simulations
m <- 100        # Number of time steps for discretization
dt <- T/m       # Time step size

# Set seed for reproducibility
set.seed(123)

# Black-Scholes price
black_scholes_call <- function(S, K, T, r, sigma) {
  d1 <- (log(S/K) + (r + sigma^2/2)*T) / (sigma*sqrt(T))
  d2 <- d1 - sigma*sqrt(T)
  price <- S*pnorm(d1) - K*exp(-r*T)*pnorm(d2)
  return(price)
}

bs_price <- black_scholes_call(S0, K, T, r, sigma)
cat("Theoretical Black-Scholes price:", bs_price, "\n")

# Part (a): Monte Carlo simulation with Euler discretization
euler_mc <- function(M, m) {
  payoffs <- numeric(M)
  
  for (i in 1:M) {
    S <- S0
    for (j in 1:m) {
      Z <- rnorm(1)
      dW <- Z * sqrt(dt)
      S <- S + r*S*dt + sigma*S*dW
    }
    payoffs[i] <- max(S - K, 0)
  }
  
  discounted_payoffs <- exp(-r*T) * payoffs
  mc_price <- mean(discounted_payoffs)
  mc_std <- sd(discounted_payoffs)
  se <- mc_std / sqrt(M)
  ci_lower <- mc_price - 1.96 * se
  ci_upper <- mc_price + 1.96 * se
  
  return(list(price = mc_price, std = mc_std, se = se, 
              ci_lower = ci_lower, ci_upper = ci_upper))
}

# Euler discretization simulation
euler_result <- euler_mc(M, m)
cat("Euler discretization MC price:", euler_result$price, "\n")
cat("95% CI: [", euler_result$ci_lower, ",", euler_result$ci_upper, "]\n")

# Part (c): Monte Carlo simulation with explicit solution
explicit_mc <- function(M) {
  Z <- rnorm(M)
  ST <- S0 * exp((r - sigma^2/2)*T + sigma*sqrt(T)*Z)
  payoffs <- pmax(ST - K, 0)
  
  discounted_payoffs <- exp(-r*T) * payoffs
  mc_price <- mean(discounted_payoffs)
  mc_std <- sd(discounted_payoffs)
  se <- mc_std / sqrt(M)
  ci_lower <- mc_price - 1.96 * se
  ci_upper <- mc_price + 1.96 * se
  
  return(list(price = mc_price, std = mc_std, se = se, 
              ci_lower = ci_lower, ci_upper = ci_upper))
}

# explicit solution simulation
explicit_result <- explicit_mc(M)
cat("Explicit solution MC price:", explicit_result$price, "\n")
cat("95% CI: [", explicit_result$ci_lower, ",", explicit_result$ci_upper, "]\n")

# Part (b): Graphical comparison for various M values
M_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000)
results <- data.frame(M = M_values, 
                      Euler_Price = numeric(length(M_values)),
                      Euler_SE = numeric(length(M_values)),
                      Explicit_Price = numeric(length(M_values)),
                      Explicit_SE = numeric(length(M_values)))

# Run simulations for different M values
for (i in 1:length(M_values)) {
  cat("Running simulation for M =", M_values[i], "\n")
  
  # Euler discretization
  euler_temp <- euler_mc(M_values[i], m)
  results$Euler_Price[i] <- euler_temp$price
  results$Euler_SE[i] <- euler_temp$se
  
  # Explicit solution
  explicit_temp <- explicit_mc(M_values[i])
  results$Explicit_Price[i] <- explicit_temp$price
  results$Explicit_SE[i] <- explicit_temp$se
}

# Create the comparison plot
ggplot(results, aes(x = M)) +
  geom_hline(yintercept = bs_price, linetype = "dashed", color = "red", 
             size = 1, alpha = 0.7) +
  geom_line(aes(y = Euler_Price, color = "Euler Discretization"), size = 1) +
  geom_ribbon(aes(ymin = Euler_Price - 1.96*Euler_SE, 
                  ymax = Euler_Price + 1.96*Euler_SE, 
                  fill = "Euler Discretization"), alpha = 0.2) +
  geom_line(aes(y = Explicit_Price, color = "Explicit Solution"), size = 1) +
  geom_ribbon(aes(ymin = Explicit_Price - 1.96*Explicit_SE, 
                  ymax = Explicit_Price + 1.96*Explicit_SE, 
                  fill = "Explicit Solution"), alpha = 0.2) +
  scale_x_log10() +
  labs(title = "Monte Carlo Option Price Estimation Convergence",
       subtitle = paste("Black-Scholes price:", round(bs_price, 4)),
       x = "Number of Simulations (M, log scale)",
       y = "Estimated Option Price",
       color = "Method", fill = "95% CI") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Additional plot to show error convergence
results$Euler_Error <- abs(results$Euler_Price - bs_price)
results$Explicit_Error <- abs(results$Explicit_Price - bs_price)

ggplot(results, aes(x = M)) +
  geom_line(aes(y = Euler_Error, color = "Euler Discretization"), size = 1) +
  geom_line(aes(y = Explicit_Error, color = "Explicit Solution"), size = 1) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Convergence of Estimation Error",
       x = "Number of Simulations (M, log scale)",
       y = "Absolute Error (log scale)",
       color = "Method") +
  theme_minimal() +
  theme(legend.position = "bottom")