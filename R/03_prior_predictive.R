# Prior predictive checks for M1 and M2. Run source("R/03_prior_predictive.R").
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(extraDistr)

# 1. Experiment 2 design and Experiment 1 reference (Robison et al., Rmd 107-144)
source("R/01_prepare_data.R")
df_design <- df_rt |> select(subject, block, goal, feedback, c_block)
subj <- as.integer(factor(df_design$subject))
N_subj <- length(unique(subj))

df_exp1 <- bind_rows(
  read_csv("data/Data/Experiment 1/no_goal.csv", show_col_types = FALSE) |> mutate(goal = -0.5),
  read_csv("data/Data/Experiment 1/goal_300.csv", show_col_types = FALSE) |> mutate(goal = 0.5)
) |>
  filter(sum(is.na(rt) | rt < 200 | rt > 3000) <= 10, .by = subject) |>
  select(subject, block, goal, rt) |>
  mutate(model = "Exp 1", iter = 0)

# 2. One prior draw per dataset (W03 slides, Chapter 17, pp. 24-26)
set.seed(123)
N_sim <- 100
p_0_sim   <- rbeta(N_sim, 8, 2)
a_sim     <- qlogis(p_0_sim)
alpha_sim <- rnorm(N_sim, log(350), 0.15)
Delta_sim <- rtnorm(N_sim, 0, 0.5, a = 0)
gamma_sim <- alpha_sim + Delta_sim

sigma_A_sim <- rtnorm(N_sim, 0.15, 0.05, a = 0)
sigma_L_sim <- rtnorm(N_sim, 0.25, 0.10, a = 0)
tau_u_sim   <- rtnorm(N_sim, 0, 0.5, a = 0)
tau_v_sim   <- rtnorm(N_sim, 0, 0.15, a = 0)

a_G_sim <- rnorm(N_sim, 0, 0.5)
m_G_sim <- rnorm(N_sim, 0, 0.075)
a_B_sim <- rnorm(N_sim, 0, 0.20)
m_B_sim <- rnorm(N_sim, 0, 0.03)
beta_L_sim  <- rnorm(N_sim, 0, 0.5)
delta_L_sim <- rnorm(N_sim, 0, 0.5)
beta_S_sim  <- rnorm(N_sim, 0, 0.075)
delta_S_sim <- rnorm(N_sim, 0, 0.075)

# 3. Draw the state and then the RT (W09 homework, Chapter 17, p. 26).
sim_rt <- function(p, mu, gamma, sigma_A, sigma_L) {
  N <- length(p)
  z <- rbern(N, prob = p)
  ifelse(z, rlnorm(N, meanlog = mu, sdlog = sigma_A),
         rlnorm(N, meanlog = gamma, sdlog = sigma_L))
}

# Store each dataset before combining them (loop adapted from W10).
simulations <- vector("list", N_sim)
for (i in 1:N_sim) {
  # Shared participant adjustments (W06 tutorial, Chapter 17, p. 37).
  u <- rnorm(N_subj, 0, tau_u_sim[i])
  v <- rnorm(N_subj, 0, tau_v_sim[i])
  eta <- a_sim[i] + u[subj] + a_G_sim[i] * df_design$goal + a_B_sim[i] * df_design$c_block
  m <- alpha_sim[i] + v[subj] + m_G_sim[i] * df_design$goal + m_B_sim[i] * df_design$c_block
  gamma_i <- gamma_sim[i]

  # Feedback changes attentiveness in M1 and attentive speed in M2.
  p_M1 <- plogis(eta + df_design$feedback * (beta_L_sim[i] + delta_L_sim[i] * df_design$goal))
  mu_M2 <- m + df_design$feedback * (beta_S_sim[i] + delta_S_sim[i] * df_design$goal)
  simulations[[i]] <- bind_rows(
    M1 = mutate(df_design, reversed = m > gamma_i,
                rt = sim_rt(p_M1, m, gamma_i, sigma_A_sim[i], sigma_L_sim[i])),
    M2 = mutate(df_design, reversed = mu_M2 > gamma_i,
                rt = sim_rt(plogis(eta), mu_M2, gamma_i, sigma_A_sim[i], sigma_L_sim[i])),
    .id = "model") |> mutate(iter = i)
}

# 4. Check the mixture before filtering. Reversed means attentive median > lapse median.
df_all <- bind_rows(df_exp1, bind_rows(simulations))
df_limits <- df_all |>
  summarize(outside_pct = 100 * mean(is.na(rt) | rt < 200 | rt > 3000),
            reversed_pct = 100 * mean(reversed), .by = c(model, iter))

# Give participants equal weight after filtering, as in 02_diagnostic_statistic.R.
df_kept <- df_all |> filter(rt >= 200, rt <= 3000)
df_subject <- df_kept |>
  group_by(model, iter, subject, goal, feedback) |>
  summarize(med = median(rt), log_sd = sd(log(rt)), slow = 100 * mean(rt > 500),
            change = median(rt[block == 5]) - median(rt[block == 1]),
            .groups = "drop")
df_checks <- df_subject |>
  summarize(mean_median_rt = mean(med), slow_pct = mean(slow),
            within_log_sd = mean(log_sd, na.rm = TRUE), between_ms = sd(med),
            block_ms = mean(change, na.rm = TRUE),
            goal_ms = mean(med[goal == 0.5]) - mean(med[goal == -0.5]),
            .by = c(model, iter)) |>
  left_join(df_limits, by = c("model", "iter"))

# Experiment 1 had trial feedback only. Reproduce the prior reference values.
df_reference <- df_subject |> filter(iter == 0)
df_reference |>
  summarize(participants = n(), mean_median_rt = mean(med), sd_log_medians = sd(log(med)),
            slow_pct = mean(slow), .by = goal) |>
  print()
df_kept |>
  filter(iter == 0) |>
  summarize(block3 = median(rt[block == 3]), q90 = quantile(rt, 0.90),
            q95 = quantile(rt, 0.95), .by = subject) |>
  summarize(mean_block3_median = mean(block3), median_log_sd = median(df_reference$log_sd),
            mean_q90 = mean(q90), mean_q95 = mean(q95)) |>
  print()
df_checks |> filter(iter == 0) |> select(-iter, -reversed_pct) |> print(width = Inf)

# Central 90% intervals across simulated datasets (W03 and W10 tutorials).
df_checks |>
  filter(iter > 0) |>
  pivot_longer(-c(model, iter), names_to = "measure") |>
  summarize(lower = quantile(value, 0.05), median = median(value),
            upper = quantile(value, 0.95), .by = c(measure, model)) |>
  print(n = Inf)

fig_rt <- ggplot(filter(df_kept, iter %in% 1:6), aes(rt)) +
  geom_histogram(bins = 60) +
  facet_grid(model ~ iter) +
  labs(x = "Simulated RT (ms)", y = "Count")
print(fig_rt)

# Same participant quantiles and feedback contrast as in 02_diagnostic_statistic.R.
probs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
df_statistic_sim <- df_kept |>
  filter(iter > 0) |>
  group_by(model, iter, subject, goal, feedback) |>
  reframe(prob = probs, rt_quantile = quantile(rt, probs)) |>
  group_by(model, iter, goal, feedback, prob) |>
  summarize(rt_quantile = mean(rt_quantile), .groups = "drop") |>
  group_by(model, iter, goal, prob) |>
  summarize(difference = rt_quantile[feedback == 0.5] - rt_quantile[feedback == -0.5],
            .groups = "drop") |>
  mutate(goal = factor(goal, levels = c(-0.5, 0.5),
                       labels = c("No specific goal", "300 ms goal")))

fig_feedback <- ggplot(df_statistic_sim, aes(prob, difference, group = iter)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_line(alpha = 0.2) +
  facet_grid(model ~ goal) +
  scale_x_continuous(breaks = probs) +
  labs(x = "RT quantile", y = "Feedback minus no feedback (ms)")
print(fig_feedback)

# Optional checks
# Count participants missing a block 1 or block 5 median after filtering.
df_subject |>
  filter(iter > 0) |>
  summarize(missing = N_subj - sum(!is.na(change)), .by = c(model, iter)) |>
  filter(missing > 0) |>
  print()
