library(tidyverse)
library(mice)

generate_data <- function(theta, n) {
  q <- 1 - theta
  sample <- rbinom(n, 1, theta)
  return(sample)
}

## Implement MAR (MCAR is a special case, with the proportions equal)
make_missing_data <- function(p_pos, p_neg, sample) {
  R <- rep(NA, length(sample))
  R[sample == 1] <- rbinom(sum(sample), 1, p_pos)
  R[sample == 0] <- rbinom(length(sample) - sum(sample), 1, p_neg)

  sample_missing <- ifelse(R == 1, NA, sample)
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

thetas <- seq(0.5, 1, by = 0.01)
results <- data.frame(theta = numeric(), sample_theta = numeric(), q_bar = numeric(), q_bar_low = numeric(), q_bar_high = numeric())
n_0 = 400000000
p_0 = thetas
a = n_0 * thetas
b = n_0 * (1-thetas)
## Uniform prior
a = thetas / thetas
b = thetas / thetas

for (i in 1:length(thetas)){
  sample <- generate_data(thetas[i], 10000)
  sample_missing <- make_missing_data(p_pos = 0.03, p_neg = 0.15, sample = sample)
  imputed_datasets <- multiple_impute(a[i], b[i], 40, sample_missing = sample_missing)
  stats <- compute_stats(imputed_datasets = imputed_datasets)
  q_bar <- sum(stats)/length(stats)
  u_bar <- sum((stats * (1-stats))/length(sample))/length(stats) ## Estimator of the variance of q
  b_m <- sum((stats - q_bar)^2)/(length(stats)-1) ## Between imputed data sets variance
  T_m <- (1 + 1/length(stats))*b_m + u_bar
  results <- rbind(results, data.frame(theta = thetas[i], sample_theta = sum(sample)/length(sample), q_bar = q_bar, q_bar_low = q_bar - 1.96*sqrt(T_m), q_bar_high = q_bar + 1.96*sqrt(T_m)))
}

ggplot(results, aes(x = theta)) + 
  geom_abline(aes(intercept = 0, slope = 1), color = "red") +
  geom_point(aes(y = sample_theta)) +
  geom_point(aes(y = q_bar), color = "lightblue") + 
  geom_errorbar(aes(ymin = q_bar_low, ymax = q_bar_high, y = q_bar), width = 0, color = "darkblue") +
  labs(x = expression(paste(theta)), y = expression(paste("Sample ", theta)))
  theme_minimal()
