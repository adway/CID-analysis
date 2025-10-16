library(tidyverse)
library(nnet)
library(MCMCpack)
library(patchwork)

state_probs <- c(0.22, 0.31, 0.22, 0.13, 0.04, 0.03, 0.02, 0.01, 0.01, 0.01)
observed_sample <- sample(
  1:10,
  size = 110000,
  replace = TRUE,
  prob = state_probs
)

n_total <- 400000
n_observed <- 110000
n_missing <- n_total - n_observed

multiple_impute_knob <- function(
  observed_sample,
  missing_num,
  B_1,
  num_imputations
) {
  p_hat <- table(observed_sample) / length(observed_sample)
  imputed_datasets <- list()
  post_params <- table(observed_sample) + 1

  for (m in 1:num_imputations) {
    p_post <- rdirichlet(1, post_params)[1, ]
    B_0_post <- log(p_post / p_post[1])
    B_total <- B_0_post + B_1
    state_probs_missing <- exp(B_total) / (sum(exp(B_total)))
    Y_missing <- sample(
      1:10,
      size = missing_num,
      replace = TRUE,
      prob = state_probs_missing
    )
    imputed_sample <- c(observed_sample, Y_missing)
    imputed_datasets[[m]] <- imputed_sample
  }

  return(imputed_datasets)
}

compute_proportions <- function(vec) {
  prop.table(table(factor(vec, levels = 1:length(B_1)))) %>% as.data.frame()
}

imputed_datasets <- multiple_impute_knob(
  observed_sample = observed_sample,
  missing_num = 600000,
  B_1 = B_1,
  num_imputations = 5
)

## Grid search over beta

B_1_grid <- seq(-2, 2, by = 0.05)
results <- data.frame()

for (i in 1:length(B_1_grid)) {
  t <- B_1_grid[i]
  # B_1 <- c(t, 0.9 * t, 0.8 * t, 0.6 * t, 0.4 * t, 0, 0, 0, -0.2 * t, -0.25 * t)
  B_1 <- c(t, t, t, 0, 0, 0, 0, 0, 0, 0)
  imputed_datasets <- multiple_impute_knob(
    observed_sample = observed_sample,
    missing_num = n_missing,
    B_1 = B_1,
    num_imputations = 5
  )
  proportion_list <- map(imputed_datasets, compute_proportions)
  avg_proportions <- bind_rows(proportion_list) %>%
    group_by(Var1) %>%
    summarise(proportion = mean(Freq), .groups = "drop") %>%
    pivot_wider(names_from = Var1, values_from = proportion)
  results <- rbind(results, data.frame(t = B_1_grid[i], avg_proportions))
}

# Decision rule -- % of observations below or at 3.0 at 85%.
worst_case <- (sum(observed_sample <= 3)) /
  (n_missing + length(observed_sample)) # Percentage below 3 if every missing guy was above 3.
best_case <- (sum(observed_sample <= 3) + n_missing) /
  (n_missing + length(observed_sample)) # Percentage below 3 if every missing guy was below 3.
percent_results <- data.frame(
  t = results[, 1],
  percentage = rowSums(results[, 2:4])
)
MAR_percent <- percent_results[which(percent_results$t == 0), 2]
util <- case_when(
  percent_results$percentage > 0.8 & MAR_percent > 0.8 ~ 1.0, # Do nothing, all clear, full utility.
  percent_results$percentage <= 0.8 & MAR_percent > 0.8 ~
    if_else(
      1 - (0.80 - percent_results$percentage) / (0.80 - worst_case) < 0,
      0,
      1 - (0.80 - percent_results$percentage) / (0.80 - worst_case)
    ), # Oh shoot, you're missing people. ### Cutoff point.
  percent_results$percentage > 0.8 & MAR_percent <= 0.8 ~
    if_else(
      1.0 - (percent_results$percentage - 0.80) / (best_case - 0.80) < 0,
      0,
      1.0 - (percent_results$percentage - 0.80) / (best_case - 0.80)
    ), # You're now paying an "annoying" amount of excess
  percent_results$percentage <= 0.8 & MAR_percent <= 0.8 ~ 1
)

util <- case_when(
  percent_results$percentage < 0.8 & MAR_percent < 0.8 ~
    1 - abs(percent_results$percentage - MAR_percent),
  percent_results$percentage >= 0.8 & MAR_percent < 0.8 ~
    1 - (0.8 - MAR_percent),
  percent_results$percentage >= 0.8 & MAR_percent >= 0.8 ~ 1,
  percent_results$percentage <= 0.8 & MAR_percent >= 0.8 ~
    0.8 - percent_results$percentage
)

MAR_percent <- 1 - MAR_percent
percent_results$percentage <- 1 - percent_results$percentage
worst_case <- 1 - worst_case # percentage above 3 if every missing guy was above 3.
best_case <- 1 - best_case # percentage above 3 if every missing guy was below 3.
a <- 1
b <- 1
C <- max(a * (worst_case - 0.20), b * (worst_case - 0.20))

util <- case_when(
  MAR_percent > 0.20 & percent_results$percentage < MAR_percent ~
    1 -
      (pmin(MAR_percent - 0.20, MAR_percent - percent_results$percentage)) *
        a /
        C,
  MAR_percent > 0.20 & percent_results$percentage >= MAR_percent ~
    1 -
      (percent_results$percentage - MAR_percent) * b / C,
  MAR_percent <= 0.20 & percent_results$percentage >= 0.20 ~
    1 -
      (percent_results$percentage - 0.20) /
        C,
  MAR_percent <= 0.20 & percent_results <= 0.20 ~ 1
)

results.diff <- data.frame(t = B_1_grid, util = util)
t_select <- c(-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2)

p1 <- ggplot(results.diff, aes(x = B_1_grid, y = util)) +
  # geom_point() +
  geom_line() +
  theme_minimal() +
  theme(
    axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank()
  ) +
  scale_x_continuous(
    breaks = seq(min(t_select), max(t_select), by = 1),
    expand = c(0, 0)
  ) +
  labs(x = "", y = "Decision Confidence")

## Visualizing the composition
results_bar_chart <- filter(results, t %in% t_select)
results_bar_chart_long <- results_bar_chart %>%
  pivot_longer(!t, names_to = "level", values_to = "percentage")
results_bar_chart_long$level <- gsub("^X", "", results_bar_chart_long$level)
order <- seq(10, 1)

p2 <- ggplot(results_bar_chart_long) +
  geom_bar(
    aes(x = t, y = percentage, fill = factor(level, order)),
    position = "stack",
    stat = "identity",
    alpha = 0.8
  ) +
  theme_minimal() +
  theme(
    axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank()
  ) +
  scale_x_continuous(expand = c(0, 0), breaks = t_select) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(y = "Percentage of Lead Level", fill = "Lead Level")


p1 / p2

B_1_grid

t_change <- results$t[which(results.diff$util < 1)[1]]

results_bar_chart_change <- filter(results, t == 0.5)
results_bar_chart_change
