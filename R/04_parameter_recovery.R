# Step 4: parameter recovery (Week 8 tutorial, Chapter 17, Section 17.1.5.1).
# From the project root: source("R/04_parameter_recovery.R")
# Sourcing this file prepares the design and functions. It does not fit a model.
library(cmdstanr)
library(bayesplot)
library(dplyr)
library(extraDistr)

# 1. Keep the participants and trials of Experiment 2. Simulate only the RTs.
source("R/01_prepare_data.R")
df_design <- df_rt |> select(subject, feedback, goal, c_block)
subj <- as.integer(factor(df_design$subject))
N_subj <- length(unique(subj))

# 2. Each scenario changes one parameter per model relative to the reference.
df_settings <- tibble(
  scenario = c("reference", "smaller_effect", "more_overlap", "fewer_lapses"),
  p_0 = c(0.80, 0.80, 0.80, 0.95),
  Delta = log(c(1.40, 1.40, 1.10, 1.40)),
  beta_L = c(0.50, 0.25, 0.50, 0.50),
  beta_S = c(-0.075, -0.0375, -0.075, -0.075)
)

# 3. As in 03_prior_predictive.R, draw the state and then the RT.
# Redraw both for rejected trials to keep the design and truncate the whole mixture.
sim_rt_truncated <- function(p, mu, gamma, sigma_A, sigma_L) {
  rt <- numeric(length(p))
  idx <- seq_along(rt)
  while (length(idx) > 0) {
    z <- rbern(length(idx), prob = p[idx])
    rt[idx] <- ifelse(z, rlnorm(length(idx), mu[idx], sigma_A),
                      rlnorm(length(idx), gamma, sigma_L))
    idx <- idx[rt[idx] < 200 | rt[idx] > 3000]
  }
  rt
}

simulate_recovery <- function(model, scenario) {
  i <- match(scenario, df_settings$scenario)
  stopifnot(model %in% c("M1", "M2"), !is.na(i))
  set.seed(123 + i)

  # Prior centers and rounded medians for the participant SDs.
  # Goal, block and interaction effects are half a prior SD from zero.
  true <- list(p_0 = df_settings$p_0[i], alpha = log(350), Delta = df_settings$Delta[i],
               sigma_A = 0.15, sigma_L = 0.25, tau_u = 0.34, tau_v = 0.10,
               a_G = 0.25, a_B = -0.10, m_G = -0.0375, m_B = 0.015)

  # The same scenario uses the same participant adjustments in both models.
  u <- rnorm(N_subj, 0, true$tau_u)
  v <- rnorm(N_subj, 0, true$tau_v)
  F_n <- df_design$feedback
  G_n <- df_design$goal
  B_n <- df_design$c_block
  eta <- qlogis(true$p_0) + u[subj] + true$a_G * G_n + true$a_B * B_n
  m <- true$alpha + v[subj] + true$m_G * G_n + true$m_B * B_n
  gamma <- true$alpha + true$Delta

  if (model == "M1") {
    true$beta_L <- df_settings$beta_L[i]
    true$delta_L <- 0.25
    p <- plogis(eta + F_n * (true$beta_L + true$delta_L * G_n))
    mu <- m
  } else {
    true$beta_S <- df_settings$beta_S[i]
    true$delta_S <- -0.0375
    p <- plogis(eta)
    mu <- m + F_n * (true$beta_S + true$delta_S * G_n)
  }

  data_sim <- list(N = nrow(df_design), N_subj = N_subj, subj = subj,
                   F = F_n, G = G_n, B = B_n,
                   rt = sim_rt_truncated(p, mu, gamma, true$sigma_A, true$sigma_L))
  list(data = data_sim, true = unlist(true))
}

# 4. Fit only the requested model and scenario. Reuse its saved fit on later runs.
run_recovery <- function(model, scenario) {
  sim <- simulate_recovery(model, scenario)
  path <- file.path("fits", paste0("recovery_", model, "_", scenario, ".rds"))
  if (file.exists(path)) {
    fit_sim <- readRDS(path)
  } else {
    dir.create("fits", showWarnings = FALSE)
    model_sim <- cmdstan_model(file.path("stan", paste0(model, ".stan")))
    fit_sim <- model_sim$sample(data = sim$data, seed = 456, chains = 4)
    fit_sim$save_object(file = path)
  }

  # 5. Inspect convergence and compare each posterior with its generating value.
  pars <- names(sim$true)
  print(fit_sim$diagnostic_summary())
  fit_sim$print(pars)
  draws <- fit_sim$draws(pars, format = "matrix")
  mcmc_recover_hist(draws, true = sim$true[colnames(draws)])
}

# Example: run_recovery("M1", "reference")
