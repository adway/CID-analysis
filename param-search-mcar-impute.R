# Simulate according to method 2
library(tidyverse)
library(mice)

n <- 10000
p_miss <- 0.25

inverse_logit <- function(x) {
  1 / (1 + exp(-x))
}

# Run a multiple imputation model using a Beta(a, b) prior for theta.
multiple_impute <- function(a, b, num_imputations, sample_missing) {
  observed_sample <- na.omit(sample_missing)
  imputed_datasets <- list()
  n_obs <- length(observed_sample)
  n_missing <- length(sample_missing) - n_obs
  k_obs <- sum(observed_sample)

  post_a <- a + k_obs
  post_b <- b + n_obs - k_obs

  for (m in 1:num_imputations) {
    post_theta <- rbeta(1, post_a, post_b)
    imputed_sample <- sample_missing
    imputed_sample[is.na(imputed_sample)] <- rbinom(n_missing, 1, post_theta)
    imputed_datasets[[m]] <- imputed_sample
  }
  return(imputed_datasets)
}

## Compute statistics
compute_stats <- function(imputed_datasets) {
  m <- length(imputed_datasets)
  statistics <- vector(mode = "numeric", length = m)
  for (m in 1:m) { 
    statistics[m] <- sum(imputed_datasets[[m]])/length(imputed_datasets[[m]])
  }
  return(statistics)
}

R <- rbinom(n, 1, 1-p_miss)
B_0 <- seq(-3, 3, by = 0.1)
B_1 <- seq(-3, 3, by = 0.1)
param_grid <- expand.grid(B_0 = B_0, B_1 = B_1)
results <- data.frame(sample_theta = numeric(), B_0 = numeric(), B_1 = numeric(), 
q_bar = numeric(), q_bar_low = numeric(), q_bar_high = numeric())

for (i in 1:nrow(param_grid)) {
  logit_pi <- param_grid$B_0[i] + param_grid$B_1[i]*R
  pi <- inverse_logit(logit_pi)
  Y <- rbinom(n, 1, pi)
  sample_missing <- ifelse(R == 0, NA, Y)
  imputed_datasets <- multiple_impute(1, 1, 40, sample_missing = sample_missing)
  stats <- compute_stats(imputed_datasets = imputed_datasets)
  q_bar <- sum(stats)/length(stats)
  u_bar <- sum((stats * (1-stats))/length(sample))/length(stats) ## Estimator of the variance of q
  b_m <- sum((stats - q_bar)^2)/(length(stats)-1) ## Between imputed data sets variance
  T_m <- (1 + 1/length(stats))*b_m + u_bar
  results <- rbind(results, data.frame(B_0 = param_grid$B_0[i], B_1 = param_grid$B_1[i], sample_theta = sum(Y)/length(Y), q_bar = q_bar, q_bar_low = q_bar - 1.96*sqrt(T_m), q_bar_high = q_bar + 1.96*sqrt(T_m)))
}

results.diff <- results %>%
  mutate(diff = sample_theta - q_bar, util = (1 - abs(sample_theta - 0.5))*(1 - abs(sample_theta - q_bar)))

ggplot(results.diff, aes(x = B_0, y = B_1, color = util)) +
  geom_point(size = 2) + # Adjust size as needed
  scale_color_gradient(low = "blue", high = "red") + # Customize gradient colors
  labs(
    x = expression(beta[0]),
    y = expression(beta[1]),
    color = "Utility"   # Label for the color scale
  ) +
  theme_minimal() # Clean theme

ggplot(results.diff, aes(x = B_0, y = B_1, color = sample_theta)) +
  geom_point(size = 2) + # Adjust size as needed
  scale_color_gradient(low = "blue", high = "red") + # Customize gradient colors
  labs(
    x = expression(beta[0]),
    y = expression(beta[1]),
    color = expression(theta)   # Label for the color scale
  ) +
  theme_minimal() # Clean theme

## 1. Fix one observed data set
## 2. Impute using MCAR
## 3. \bar{q} estimate

## Estimate missing proportion
## Choice 1: Generate an entirely new data set.
## -- Generate for R = 0 from the estimate of \beta_0
## -- Generate for R = 1 and turn the knob.
## -- This provides a sample theta
## (XX) Choice 2: Generate new imputations.
## -- Leave R as found
## -- Leave votes for R = 0 (not missing)
## -- Generate new imputations over a grid of \beta. 
## -- Can we use the imputation rules? (MI rules assume everything is being estimated.)
## -- \abs{\bar{q}_0 - \bar{q}_c}