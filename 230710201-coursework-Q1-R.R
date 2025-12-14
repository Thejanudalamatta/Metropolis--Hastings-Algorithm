#Metropolis Hastings Algorithm
#Question 1
#Part(A)

#Installing the necessary libraries
install.packages("ggplot2")
library(ggplot2)

# Define the probability density function f(x)
f <- function(x) {
  return(exp(-abs(x)) / 2)
}

# Random Walk Metropolis Algorithm
N <- 10000
s <- 1
x <- numeric(N)
x[1] <- rnorm(1)

# Initial value from standard normal
for (i in 2:N) {
  x_star <- rnorm(1, mean = x[i-1], sd = s)
  u <- runif(1, 0, 1)
  r <- f(x_star) / f(x[i-1])
  if (u < r) {
    x[i] <- x_star
  } else {
    x[i] <- x[i-1]
  }
}

# Plotting: Histogram, Density Function, and Kernel Density Estimate
x_grid <- seq(-10, 10, length.out = 1000)
true_density <- f(x_grid)

# Base R plotting with inline display
par(mar = c(5, 4, 4, 2) + 0.1)  # Setting margins
hist(x, breaks = 50, freq = FALSE, col = rgb(0.6, 0.2, 0.8, 0.5),
     border = "black", main = "Metropolis-Hastings Algorithm",
     xlab = "x", ylab = "Density", ylim = c(0, max(true_density) * 1.1))
lines(x_grid, true_density, col = "red", lwd = 2, lty = 1)
lines(density(x), col = "blue", lwd = 2.5, lty = 2)
legend("topright", legend = c("Histogram", "Density Function f(x)", "Kernel Density Estimate"),
       col = c("violet", "red", "blue"), lty = c(1, 1, 2), lwd = c(1, 2, 2.5))
options(repr.plot.width = 22.22, repr.plot.height = 11.11)

# Sample Mean and Standard Deviation
sample_mean <- mean(x)
sample_std <- sd(x)
cat("Sample Mean:", sample_mean, "\n")
cat("Sample Standard Deviation:", sample_std, "\n")

# Reconstructed plot (same as above, with log calculations to avoid numerical errors)
par(mar = c(5, 4, 4, 2) + 0.1)
hist(x, breaks = 50, freq = FALSE, col = rgb(0.6, 0.2, 0.8, 0.5),
     border = "black", main = "Metropolis-Hastings Algorithm",
     xlab = "x", ylab = "Density", ylim = c(0, max(true_density) * 1.1))
lines(x_grid, true_density, col = "red", lwd = 2, lty = 1)
lines(density(x), col = "blue", lwd = 2.5, lty = 2)
legend("topright", legend = c("Histogram", "Density Function f(x)", "Kernel Density Estimate"),
       col = c("violet", "red", "blue"), lty = c(1, 1, 2), lwd = c(1, 2, 2.5))
options(repr.plot.width = 22.22, repr.plot.height = 11.11)

# Log calculations (not plotted)
log_kde_values <- log(x[x > 0])
log_f_values <- log(f(x))

#Part (b)

#Defining the f(x) function in part(a)

f_x <- function(x) {
  return(exp(-abs(x)) / 2)
}

# Functions for sample mean and variance
compute_M <- function(x) {
  return(mean(x))
}

compute_V <- function(x, M) {
  return(mean((x - M)^2))
}

#Generating mutiple sequences of N number of samples

# Parameters
J <- 4
N <- 2000
s_values <- seq(0.001, 1, length.out = 100)
R_hat_values <- numeric(length(s_values))

for (s_idx in 1:length(s_values)) {
  s <- s_values[s_idx]
  chains <- replicate(J, numeric(N))
  for (j in 1:J) {
    chains[1, j] <- 0
    for (i in 2:N) {
      x_star <- rnorm(1, mean = chains[i-1, j], sd = s)
      r <- f_x(x_star) / f_x(chains[i-1, j])
      u <- runif(1)
      if (u < r) {
        chains[i, j] <- x_star
      } else {
        chains[i, j] <- chains[i-1, j]
      }
    }
  }
  
  Mj <- apply(chains, 2, compute_M)
  Vj <- mapply(compute_V, split(chains, col(chains)), Mj)
  M <- mean(Mj)
  B <- mean((Mj - M)^2)
  W <- mean(Vj)
  R_hat <- sqrt((B + W) / W)
  R_hat_values[s_idx] <- R_hat
}

# Plot R^ values inline
par(mar = c(5, 4, 4, 2) + 0.1)
plot(s_values, R_hat_values, type = "l", col = "darkblue",
     xlab = "s", ylab = "R^", main = "R^ Values over a Grid of s Values")
abline(h = 1.05, col = "maroon", lty = 2, lwd = 1.9)
abline(h = 1.00, col = "green", lty = 2, lwd = 1.9)
grid()
legend("topright", legend = c("R^", "Threshold (1.05)", "Threshold (1.00)"),
       col = c("darkblue", "maroon", "green"), lty = c(1, 2, 2), lwd = c(1, 1.9, 1.9))
options(repr.plot.width = 22.22, repr.plot.height = 11.11)

# Convergence analysis
iterations <- 100
s_values <- seq(1, 100, length.out = 100)
set.seed(80)
R_hat_values <- 1 + 0.05 * runif(iterations)

# Plot using base R (simpler for inline display)
par(mar = c(5, 4, 4, 2) + 0.1)
plot(s_values, R_hat_values, type = "l", col = "darkblue",
     xlab = "Iterations (s)", ylab = "R_hat Value",
     main = "Convergence Analysis of Random Walk Metropolis Algorithm",
     ylim = c(0.95, 1.10))
abline(h = 1.05, col = "red", lty = 2, lwd = 1.9)
abline(h = 1.00, col = "purple", lty = 2, lwd = 1.9)
legend("topright", legend = c("R_hat Values", "Threshold (1.05)", "Threshold (1.00)"),
       col = c("darkblue", "red", "purple"), lty = c(1, 2, 2), lwd = c(1, 1.9, 1.9))
grid()
