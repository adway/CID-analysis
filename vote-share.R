library(tidyverse)
library(ggrepel)
library(patchwork)
library(data.table)
library(rstanarm)

data <- fread("hibbs.dat")
vote_model <- lm(vote ~ growth, data = data)

ggplot(data, aes(x = growth, y = vote)) +
  geom_point(color = "black", size = 3) + # Scatter points
  geom_text_repel(aes(label = year)) + # Labels with repelling
  theme_minimal() +
  theme(
    axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank()
  ) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(
    x = "Weighted Average Growth in Personal Income",
    y = "Incumbent Party's Vote Share"
  )

x <- -0.728
x_min <- -1.363
x_max <- 0
new_x <- data.frame(growth = seq(x - 4, x + 4, by = 0.01))

preds <- predict(
  vote_model,
  newdata = new_x,
  interval = "confidence",
  level = 0.95
)
preds <- cbind(new_x, preds)

base <- predict(
  vote_model,
  newdata = data.frame(growth = x),
  interval = "confidence",
  level = 0.95
)

high_0 <- base[, 3]
low_0 <- base[, 2]
candA.0 = ifelse(pmin(low_0 - 50, high_0 - 50) > 0, 1, 0)
candB.0 = ifelse(pmax(low_0 - 50, high_0 - 50) < 0, 1, 0)
unsure.0 = ifelse(
  pmax(low_0 - 50, high_0 - 50) > 0 & pmin(low_0 - 50, high_0 - 50) < 0,
  1,
  0
)

results <- data.frame(preds)
results$overlap <- pmin(results$upr, high_0) - pmax(results$lwr, low_0)
results$overlap <- ifelse(results$overlap < 0, 0, results$overlap)
results$J_k <- 0.5 *
  (results$overlap /
    (high_0 - low_0) +
    results$overlap / (results$upr - results$lwr))
results$candA <- ifelse(pmin(results$lwr - 50, results$upr - 50) > 0, 1, 0)
results$candB <- ifelse(pmax(results$lwr - 50, results$upr - 50) < 0, 1, 0)
results$unsure <- ifelse(
  pmax(results$lwr - 50, results$upr - 50) > 0 &
    pmin(results$upr - 50, results$lwr - 50) < 0,
  1,
  0
)

results$D <- ifelse(
  results$candA == candA.0 &
    results$candB == candB.0 &
    results$unsure == unsure.0,
  1,
  0
)
results$utility <- results$D * (1 + results$J_k)

results$t <- results$growth - x

first_zero <- which(results$utility == 0)[1]
t_zero <- results$t[first_zero]
overlapg50 <- which(results$J_k > 0.5)
results$t[overlapg50[1]]
results$t[overlapg50[length(overlapg50)]]

p1 <- ggplot(results, aes(x = t, y = utility)) +
  geom_point(size = 0.05) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  geom_vline(xintercept = x_min - x, linetype = "dashed", color = "purple") +
  geom_vline(xintercept = x_max - x, linetype = "dashed", color = "purple") +
  scale_x_continuous(
    breaks = sort(unique(round(
      c(pretty(results$t), c(x_min - x, x_max - x, t_zero)),
      2
    ))),
    guide = guide_axis(angle = 45)
  ) +
  labs(x = "t", title = "Confidence in Decision", y = "CID") +
  theme_minimal() +
  theme(
    axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank()
  )

results_slice <- results %>%
  slice(seq(1, n(), by = 15))

p2 <- ggplot(results_slice, aes(x = t, y = fit)) +
  geom_rect(
    aes(xmin = -Inf, xmax = Inf, ymin = low_0, ymax = high_0),
    fill = "lightblue",
    alpha = 0.3
  ) +
  geom_point() +
  geom_errorbar(aes(ymin = lwr, ymax = upr)) +
  labs(x = "t", title = "Confidence Intervals", y = "Intervals") +
  theme_minimal() +
  theme(
    axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank()
  )

p1 / p2
