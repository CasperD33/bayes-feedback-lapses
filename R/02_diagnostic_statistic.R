# Step 3: the diagnostic statistic in the observed data (Figure 1).
# Run from the repository root: source("R/02_diagnostic_statistic.R")

library(dplyr)
library(ggplot2)

source("R/01_prepare_data.R")

# Quantiles that describe the fast RTs (0.1), the median (0.5), and the tail (0.9)
probs <- c(0.1, 0.3, 0.5, 0.7, 0.9)

# RT quantiles of each participant
df_quantiles <- df_rt |>
  group_by(subject, goal, feedback) |>
  reframe(prob = probs, rt_quantile = quantile(rt, probs))

# Average over the participants of each group (vincentizing)
df_quantiles_group <- df_quantiles |>
  group_by(goal, feedback, prob) |>
  summarize(rt_quantile = mean(rt_quantile), .groups = "drop")

# The statistic: feedback minus no feedback, per goal condition and quantile
df_statistic <- df_quantiles_group |>
  group_by(goal, prob) |>
  # within each goal and quantile, subtract the no-feedback value from the feedback value
  summarize(difference = rt_quantile[feedback == 0.5] - rt_quantile[feedback == -0.5],
            .groups = "drop") |>
  mutate(goal = factor(ifelse(goal == 0.5, "300 ms goal", "no specific goal"),
                       levels = c("no specific goal", "300 ms goal")))

df_statistic

# Figure 1: M1 predicts a difference near 0 at the fast quantiles, M2 does not
ggplot(df_statistic, aes(x = prob, y = difference)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line() +
  geom_point() +
  facet_wrap(~ goal) +
  scale_x_continuous(breaks = probs) +
  labs(x = "quantile of the RT distribution",
       y = "feedback minus no feedback (ms)")
