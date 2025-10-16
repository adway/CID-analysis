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

library(tidyverse)

inverse_logit <- function(x) {
  1 / (1 + exp(-x))
}

multiple_impute_knob <- function(sample_missing, B_1, num_imputations) {
  observed_sample <- na.omit(sample_missing)
  p_hat <- length(observed_sample) / length(sample_missing)
  imputed_datasets <- list()
  n_obs <- length(observed_sample)
  n_missing <- length(sample_missing) - n_obs
  k_obs <- sum(observed_sample)
  post_a <- 1 + k_obs
  post_b <- 1 + n_obs - k_obs

  for (m in 1:num_imputations) {

    # First draw from the posterior
    pi_post <- rbeta(1, post_a, post_b)
    B_0_post <- log(pi_post / (1- pi_post))
    logit_pi_miss <- rep(B_0_post + B_1, n_missing)
    pi_miss <- inverse_logit(logit_pi_miss)
    Y_miss <- rbinom(n_missing, 1, pi_miss)
    imputed_sample <- sample_missing
    imputed_sample[is.na(imputed_sample)] <- Y_miss
    imputed_datasets[[m]] <- imputed_sample
  }
  return(imputed_datasets)
}

compute_stats <- function(imputed_datasets) {
  m <- length(imputed_datasets)
  statistics <- vector(mode = "numeric", length = m)
  for (m in 1:m) { 
    statistics[m] <- sum(imputed_datasets[[m]])/length(imputed_datasets[[m]])
  }
  return(statistics)
}


n <- 10000
p_miss <- 0.25
R <- rbinom(n, 1, p_miss)
B_0 <- -0.5
B_1 <- 1.7
logit_pi <- B_0 + B_1*R
pi <- inverse_logit(logit_pi)
Y <- rbinom(n, 1, pi)
sum(Y)/length(Y)
sample_missing <- ifelse(R == 1, NA, Y)

results <- data.frame(B_1 = numeric(), q_bar_c = numeric())

B_1_grid <- seq(-3, 3, by = 0.05)

for (i in 1:length(B_1_grid)) {
  imputed_datasets <- multiple_impute_knob(sample_missing = sample_missing, B_1 = B_1_grid[i], 
    num_imputations = 5)
  stats <- compute_stats(imputed_datasets = imputed_datasets)
  q_bar <- sum(stats)/length(stats)
  u_bar <- sum((stats * (1-stats))/length(sample))/length(stats) ## Estimator of the variance of q
  b_m <- sum((stats - q_bar)^2)/(length(stats)-1) ## Between imputed data sets variance
  T_m <- (1 + 1/length(stats))*b_m + u_bar
  results <- rbind(results, data.frame(B_1 = B_1_grid[i], q_bar_c = q_bar))
}

imputed_0 <- multiple_impute_knob(sample_missing =  sample_missing, B_1 = 0, num_imputations = 5)
stats_0 <- compute_stats(imputed_datasets = imputed_0)
q_bar_0 <- sum(stats_0)/length(stats_0)
true_q <- sum(Y)/length(Y)
  
epsilon <- 0.03
results.diff <- results %>%
  mutate(diff = q_bar_c - q_bar_0, util = case_when(
    (q_bar_c - 0.5)*(q_bar_0 - 0.5) < 0 ~ 0, 
    (q_bar_c - 0.5)*(q_bar_0 - 0.5) > 0 ~ 1 - abs(q_bar_c - q_bar_0)/(max(results$q_bar_c - q_bar_0)))
  )

ggplot(results.diff, aes(x = B_1, y = util)) +
  geom_point() +
  # scale_color_gradientn(colors = c("red", "black", "blue")) + 
  theme_minimal()

## Questions
# - How to generate from posterior.