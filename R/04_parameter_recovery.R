# Step 4: parameter recovery (Week 8 tutorial, Chapter 17, Section 17.1.5.1).
# From the project root: source("R/04_parameter_recovery.R")
# Sourcing this file prepares the design and functions. It does not fit a model.
# Workflow: simulate known values -> fit the model -> compare posterior and truth.

library(cmdstanr)
library(bayesplot)
library(dplyr)
library(extraDistr)

# 1. Keep the participants and trials of Experiment 2. Simulate only the RTs.
source("R/01_prepare_data.R")

# Consecutive participant indices connect each trial to its shared adjustment.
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

  # idx contains only trials still outside the analysis window.
  # Redrawing the state as well as the RT truncates the mixture as a whole.
  while (length(idx) > 0) {
    z <- rbern(length(idx), prob = p[idx])
    rt[idx] <- ifelse(z, rlnorm(length(idx), mu[idx], sigma_A),
      rlnorm(length(idx), gamma, sigma_L)
    )
    idx <- idx[rt[idx] < 200 | rt[idx] > 3000]
  }

  rt
}

# Generate RTs from known population values so posterior estimates can be checked.
# The scenario seed fixes the dataset, including the participant adjustments.
simulate_recovery <- function(model, scenario) {
  i <- match(scenario, df_settings$scenario)
  stopifnot(model %in% c("M1", "M2"), !is.na(i))
  # Resetting this seed makes the same scenario reproducible when loading fits.
  set.seed(123 + i)

  # Prior centers and rounded medians for the participant SDs.
  # Goal, block and interaction effects are half a prior SD from zero.
  true <- list(
    p_0 = df_settings$p_0[i], alpha = log(350), Delta = df_settings$Delta[i],
    sigma_A = 0.15, sigma_L = 0.25, tau_u = 0.34, tau_v = 0.10,
    a_G = 0.25, a_B = -0.10, m_G = -0.0375, m_B = 0.015
  )

  # The same scenario uses the same participant adjustments in both models.
  u <- rnorm(N_subj, 0, true$tau_u)
  v <- rnorm(N_subj, 0, true$tau_v)
  F_n <- df_design$feedback
  G_n <- df_design$goal
  B_n <- df_design$c_block

  # eta is baseline attentive log-odds; m is baseline attentive log median RT.
  eta <- qlogis(true$p_0) + u[subj] + true$a_G * G_n + true$a_B * B_n
  m <- true$alpha + v[subj] + true$m_G * G_n + true$m_B * B_n
  gamma <- true$alpha + true$Delta

  # M1 puts feedback in the state probability; M2 puts it in attentive speed.
  # plogis() converts log-odds to a probability between zero and one.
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

  # The data list uses exactly the names declared in the Stan data block.
  data_sim <- list(
    N = nrow(df_design),
    N_subj = N_subj,
    subj = subj,
    F = F_n,
    G = G_n,
    B = B_n,
    rt = sim_rt_truncated(p, mu, gamma, true$sigma_A, true$sigma_L)
  )

  list(data = data_sim, true = unlist(true))
}

# 4. Starting values for four chains, generated separately from the simulated RTs.
# These are initial guesses for sampling, not the values used to generate the data.
recovery_init <- function(model, n_subj) {
  set.seed(457)

  lapply(seq_len(4), function(chain) {
    x <- list(
      p_0 = runif(1, .7, .9), alpha = rnorm(1, log(350), .05),
      Delta = runif(1, .2, .5), sigma_A = runif(1, .12, .18),
      sigma_L = runif(1, .2, .3), tau_u = runif(1, .2, .4),
      tau_v = runif(1, .05, .12), z_u = rnorm(n_subj, 0, .1),
      z_v = rnorm(n_subj, 0, .1), a_G = 0, a_B = 0, m_G = 0, m_B = 0
    )
    x[[if (model == "M1") "beta_L" else "beta_S"]] <- 0
    x[[if (model == "M1") "delta_L" else "delta_S"]] <- 0
    x
  })
}

# 5. Check mixing and sampling quality using the saved posterior draws.
# R-hat checks agreement between chains; ESS measures effective information.
inspect_m1 <- function(fit, output_dir, model = "M1") {
  stopifnot(model %in% c("M1", "M2"))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  pars <- c(
    "p_0", "alpha", "Delta", "sigma_A", "sigma_L", "tau_u", "tau_v",
    "a_G", "a_B", "m_G", "m_B", "beta_L", "delta_L", "z_u", "z_v", "u", "v"
  )
  if (model == "M2") {
    pars[pars == "beta_L"] <- "beta_S"
    pars[pars == "delta_L"] <- "delta_S"
  }

  summary <- fit$summary(pars)
  diagnostics <- fit$diagnostic_summary()

  # Require R-hat <= 1.01 and at least 400 bulk and tail effective draws.
  ok <- with(summary, is.finite(rhat) & rhat <= 1.01 &
    is.finite(ess_bulk) & ess_bulk >= 400 &
    is.finite(ess_tail) & ess_tail >= 400)

  # Also require no divergences or treedepth hits, and E-BFMI above 0.3.
  numerical_pass <- all(ok) && all(diagnostics$num_divergent == 0) &&
    all(diagnostics$num_max_treedepth == 0) &&
    all(is.finite(diagnostics$ebfmi) & diagnostics$ebfmi > .3)

  # Store the numerical assessment separately from the visual diagnostics.
  write.csv(summary, file.path(output_dir, "parameters.csv"), row.names = FALSE)
  write.csv(summary[!ok, ], file.path(output_dir, "failed_parameters.csv"), row.names = FALSE)
  saveRDS(diagnostics, file.path(output_dir, "sampler_diagnostics.rds"))

  draws <- fit$draws(pars)
  population <- pars[1:13]
  participant <- summary$variable[grepl("[", summary$variable, fixed = TRUE)]
  worst <- head(summary$variable[order(-summary$rhat)], 10)

  # Save diagnostic plots as JPGs.
  plot_dir <- file.path(dirname(output_dir), "plots", "diagnostics")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  save_plot <- function(directory, name, plot, width, height) {
    ggplot2::ggsave(file.path(directory, paste0(name, ".jpg")), plot = plot,
                    width = width, height = height, dpi = 300,
                    quality = 95, bg = "white")
  }
  selected <- unique(c(population, worst))
  save_plot(plot_dir, "traces", mcmc_trace(draws, pars = selected), 12, 9)
  save_plot(plot_dir, "ranks", mcmc_rank_overlay(draws, pars = selected), 12, 9)
  save_plot(plot_dir, "autocorrelation",
            mcmc_acf(draws, pars = c("alpha", "m_G", "tau_v", "Delta")), 12, 9)

  jpeg(file.path(plot_dir, "pairs.jpg"), width = 12, height = 9,
       units = "in", res = 300, quality = 95, bg = "white")
  tryCatch(
    print(mcmc_pairs(draws, pars = c("alpha", "m_G", "tau_v", "Delta", "p_0"))),
    finally = dev.off()
  )

  # Save individual population diagnostics alongside the overview plots.
  for (parameter in population) {
    parameter_dir <- file.path(plot_dir, parameter)
    dir.create(parameter_dir, recursive = TRUE, showWarnings = FALSE)
    save_plot(parameter_dir, "trace", mcmc_trace(draws, pars = parameter), 8, 4)
    save_plot(parameter_dir, "rank", mcmc_rank_overlay(draws, pars = parameter), 8, 4)
    save_plot(parameter_dir, "autocorrelation", mcmc_acf(draws, pars = parameter), 8, 4)
  }

  # Keep all participant traces, split into readable groups of 12 parameters.
  participant_groups <- split(participant, ceiling(seq_along(participant) / 12))
  for (i in seq_along(participant_groups)) {
    save_plot(plot_dir, sprintf("participant_traces_%03d", i),
              mcmc_trace(draws, pars = participant_groups[[i]]), 12, 9)
  }

  # Passing numerical thresholds does not replace reviewing the plots.
  print(summary[!ok, ])
  print(diagnostics)
  list(
    numerical_pass = isTRUE(numerical_pass), visual_pass = FALSE,
    summary = summary, diagnostics = diagnostics
  )
}

# Fit one model and scenario, or reuse its completed chain CSVs.
# Example: run_recovery("M1", "smaller_effect")
# Sourcing this file still does not start sampling.
run_recovery <- function(model, scenario) {
  sim <- simulate_recovery(model, scenario)
  run_dir <- file.path("fits", paste0("recovery_", model, "_", scenario))
  cache <- file.path(run_dir, "completed.rds")

  # Reuse a fit only if its simulated data, Stan source and CSV files match.
  # Even comments in the Stan file affect this exact source-text check.
  if (file.exists(cache)) {
    saved <- readRDS(cache)
    stopifnot(identical(saved$data, sim$data),
              identical(saved$source, readLines(file.path("stan", paste0(model, ".stan")))),
              all(file.exists(saved$csv_files)))
    fit_sim <- as_cmdstan_fit(saved$csv_files)
  } else {
    # Keep incomplete or previous runs in their own folders.
    output_dir <- file.path(run_dir, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%OS6")))
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    model_sim <- cmdstan_model(file.path("stan", paste0(model, ".stan")))
    fit_sim <- model_sim$sample(
      data = sim$data, init = recovery_init(model, sim$data$N_subj),
      seed = 456, chains = 4, parallel_chains = 4,
      iter_warmup = 1000, iter_sampling = 3000,
      adapt_delta = .95, max_treedepth = 10, refresh = 50,
      output_dir = output_dir
    )
    stopifnot(length(fit_sim$return_codes()) == 4,
              all(fit_sim$return_codes() == 0))
    # Cache persistent CSV paths instead of loading all trial-level draws into RAM.
    saveRDS(list(data = sim$data, true = sim$true,
                 source = readLines(file.path("stan", paste0(model, ".stan"))),
                 csv_files = normalizePath(fit_sim$output_files())), cache)
  }

  # Diagnostics must be reviewed before interpreting recovery.
  # Compare only parameters with known generating values in the recovery plot.
  pars <- names(sim$true)
  print(fit_sim$diagnostic_summary())
  fit_sim$print(pars)
  draws <- fit_sim$draws(pars, format = "matrix")
  recovery_plot <- mcmc_recover_hist(draws, true = sim$true[colnames(draws)])
  plot_dir <- file.path(run_dir, "plots", "recovery")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(plot_dir, "recovery_histograms.jpg"), recovery_plot,
                 width = 12, height = 9, dpi = 300, quality = 95, bg = "white")
  invisible(fit_sim)
}

# Run in R from the project root (replace M1 with M2 for the other model):
# source("R/04_parameter_recovery.R")
# fit_M1_reference <- run_recovery("M1", "reference")
# Other scenarios: "smaller_effect", "more_overlap", "fewer_lapses".
# for (scenario in df_settings$scenario) run_recovery("M1", scenario)
