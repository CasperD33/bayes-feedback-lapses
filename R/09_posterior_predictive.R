# Run from the project root. Step 3 quantiles and Module 10 replicated summaries.
source("R/06_prior_sensitivity.R")
library(ggplot2)
out <- "reports/results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
probs <- c(.1, .3, .5, .7, .9)
groups <- expand.grid(F = c(-.5, .5), G = c(-.5, .5))
subjects <- split(seq_len(data_real$N), data_real$subj)

# Columns follow the four feedback-by-goal groups, with five quantiles each.
group_quantiles <- function(rt) {
  averages <- list()
  for (g in seq_len(nrow(groups))) {
    in_group <- data_real$F == groups$F[g] & data_real$G == groups$G[g]
    ids <- unique(data_real$subj[in_group])
    averages[[g]] <- 0
    for (id in ids) {
      # Same as quantile() for each replicated dataset, with equal participant weights.
      q <- matrixStats::rowQuantiles(rt, cols = subjects[[id]], probs = probs,
                                    drop = FALSE, useNames = FALSE)
      averages[[g]] <- averages[[g]] + q / length(ids)
    }
  }
  do.call(cbind, averages)
}

# Compare observed and replicated data with the exact same statistic.
feedback <- rep(groups$F, each = length(probs))
contrast <- function(x) {
  x[, feedback == .5, drop = FALSE] - x[, feedback == -.5, drop = FALSE]
}
obs <- group_quantiles(matrix(data_real$rt, nrow = 1))
observed <- as.numeric(contrast(obs))
summary_rows <- function(x, truth) {
  q <- t(apply(x, 2, quantile, c(.025, .5, .975)))
  data.frame(observed = as.numeric(truth), lower = q[, 1], median = q[, 2], upper = q[, 3],
             outside = as.numeric(truth) < q[, 1] | as.numeric(truth) > q[, 3])
}
effects <- checks <- group_checks <- lines_rep <- list()
goal_labels <- factor(c("No specific goal", "300 ms goal"), levels = c("No specific goal", "300 ms goal"))
set.seed(123)
plot_rows <- list(M1 = sample(12000, 100), M2 = sample(12000, 100))
for (m in c("M1", "M2")) {
  fit <- load_sensitivity(m, "original")
  rt_pred <- fit$draws("rt_pred", format = "matrix")
  y <- group_quantiles(rt_pred)

  pars <- if (m == "M1") c("p_0", "u", "a_G", "a_B", "beta_L", "delta_L") else
    c("alpha", "v", "m_G", "m_B", "beta_S", "delta_S")
  x <- fit$draws(pars, format = "matrix")
  # feedback_effects() uses Stan CSV names such as u.1 and v.1.
  colnames(x) <- sub("\\[([0-9]+)\\]", ".\\1", colnames(x))
  rm(fit, rt_pred)
  gc()
  effects[[m]] <- feedback_effects(m, x)
  group_checks[[m]] <- data.frame(model = m, groups[rep(1:4, each = 5), ], prob = rep(probs, 4),
                                  summary_rows(y, obs))
  differences <- contrast(y)
  checks[[m]] <- data.frame(model = m, goal = rep(goal_labels, each = 5),
                            prob = rep(probs, 2), summary_rows(differences, observed))
  # Module 10: plot 100 replicated datasets, summarize all 12,000.
  rows <- plot_rows[[m]]
  lines_rep[[m]] <- data.frame(checks[[m]][rep(1:10, 100), 1:3],
    draw = rep(1:100, each = 10), difference = as.vector(t(differences[rows, ])))
}
checks <- bind_rows(checks)
lines_rep <- bind_rows(lines_rep)
write.csv(bind_rows(effects), file.path(out, "effects.csv"), row.names = FALSE)
write.csv(checks, file.path(out, "contrasts.csv"), row.names = FALSE)
write.csv(bind_rows(group_checks), file.path(out, "groups.csv"), row.names = FALSE)
p <- ggplot(lines_rep, aes(prob, difference)) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = .3) +
  geom_line(aes(group = draw), colour = "grey45", alpha = .14, linewidth = .25) +
  geom_line(data = checks, aes(y = observed), colour = "#3b7ea1") +
  geom_point(data = checks, aes(y = observed), colour = "#3b7ea1", size = 1.3) +
  facet_grid(model ~ goal) + scale_x_continuous(breaks = probs) +
  labs(x = "RT quantile", y = "Feedback minus no feedback (ms)") +
  theme_bw(base_size = 8)
dir.create("figures", showWarnings = FALSE)
ggsave("figures/posterior_predictive.png", p, width = 3.45, height = 2.85, dpi = 350)
