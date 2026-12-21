# Step 5. From the project root:
# source("R/06_prior_sensitivity.R")  # no sampling
# run_sensitivity("M1", "narrow")    # one fit
# run_all_sensitivity()              # four fits, skipping saved ones
# compare_sensitivity()              # estimates and Bayes factors (polspline)
# Run R/10_cross_validation.R separately for LOO and Pareto k.
if (dir.exists("fits/R-library")) .libPaths(c("fits/R-library", .libPaths()))
source("R/07_fit_real_data.R")

# As in tutorial 10.2 (sigma_gamma), pass the prior SD as data. Vary both feedback
# terms together because either can change a goal-specific contrast.
# The shared lapse priors stay fixed to isolate feedback prior sensitivity.
widths <- c(narrow = 0.5, original = 1, wide = 2)
baseline_sd <- c(M1 = 0.5, M2 = 0.075)
folder <- "fits/sensitivity"

# These Stan files keep log_lik for LOO and omit rt_pred to save space.
sensitivity_file <- function(model) {
  file.path("stan", paste0(model, "_sensitivity.stan"))
}

# Earlier fits stored the first two data-block lines in one string.
# Compare the full Stan text so both storage formats work.
same_code <- function(saved_code, model) {
  identical(paste(saved_code, collapse = "\n"),
            paste(readLines(sensitivity_file(model)), collapse = "\n"))
}

run_sensitivity <- function(model, prior) {
  stopifnot(model %in% names(baseline_sd), prior %in% c("narrow", "wide"))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(folder, paste0(model, "_", prior, ".rds"))
  if (file.exists(path)) return(invisible(load_sensitivity(model, prior)))

  inputs <- c(data_real, list(feedback_sd = baseline_sd[[model]] * widths[[prior]]))
  file <- sensitivity_file(model)
  code <- readLines(file)
  stan_model <- cmdstan_model(file)
  fit <- stan_model$sample(
    data = inputs, init = recovery_init(model, data_real$N_subj),
    seed = 456, chains = 4, parallel_chains = 4,
    iter_warmup = 1000, iter_sampling = 3000,
    adapt_delta = 0.95, max_treedepth = 10, refresh = 100
  )
  stopifnot(length(fit$return_codes()) == 4, all(fit$return_codes() == 0))
  # Materialize draws before temporary chain files disappear.
  fit$draws()
  fit$sampler_diagnostics()
  saveRDS(list(data = inputs, code = code, fit = fit), paste0(path, ".partial"))
  stopifnot(file.rename(paste0(path, ".partial"), path))
  print(fit$diagnostic_summary())
  invisible(fit)
}

run_all_sensitivity <- function() {
  for (model in names(baseline_sd)) for (prior in c("narrow", "wide")) {
    message(model, " ", prior)
    run_sensitivity(model, prior)
    gc()
  }
}

# Read only. Never trigger a missing fit during comparison.
load_sensitivity <- function(model, prior) {
  if (prior == "original") {
    saved <- readRDS(file.path("fits", paste0("real_", model), "completed.rds"))
    stopifnot(identical(saved$data, data_real),
              identical(saved$source, readLines(file.path("stan", paste0(model, ".stan")))),
              length(saved$csv_files) == 4, all(file.exists(saved$csv_files)))
    return(as_cmdstan_fit(saved$csv_files))
  }
  saved <- readRDS(file.path(folder, paste0(model, "_", prior, ".rds")))
  sd_prior <- baseline_sd[[model]] * widths[[prior]]
  stopifnot(identical(saved$data, c(data_real, list(feedback_sd = sd_prior))),
            same_code(saved$code, model))
  saved$fit
}

# Module 10.2: Savage-Dickey BF10 = prior density / posterior density at zero.
# Each individual test leaves the other coefficient free.
bf10 <- function(draws, sd_prior) {
  prior_at_zero <- dnorm(0, 0, sd_prior)
  post_at_zero <- polspline::dlogspline(0, polspline::logspline(draws))
  prior_at_zero / post_at_zero
}

# Removing feedback entirely requires beta AND delta to be zero.
# Extend the tutorial to a joint density with Gaussian kernels on paired draws.
# Compare bandwidths: unstable ratios or sparse draws near zero need review.
joint_bf10 <- function(beta, delta, sd_prior, scale = 1) {
  kernel_beta <- dnorm(beta, 0, scale * bw.nrd0(beta))
  kernel_delta <- dnorm(delta, 0, scale * bw.nrd0(delta))
  # Independent priors, but keep beta and delta paired within each posterior draw.
  prior_at_zero <- dnorm(0, 0, sd_prior)^2
  post_at_zero <- mean(kernel_beta * kernel_delta)
  prior_at_zero / post_at_zero
}

compare_sensitivity <- function() {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  results <- list()
  for (prior in names(widths)) {
    for (model in names(baseline_sd)) {
      fit <- load_sensitivity(model, prior)
      sd_prior <- baseline_sd[[model]] * widths[[prior]]
      pars <- if (model == "M1") c("beta_L", "delta_L") else c("beta_S", "delta_S")
      draws <- fit$draws(pars, format = "matrix")
      beta <- draws[, pars[1]]
      delta <- draws[, pars[2]]
      key <- paste(model, prior, sep = "_")
      check <- inspect_m1(fit, file.path(folder, key, "diagnostics"), model)
      results[[key]] <- data.frame(
        model, prior, sd_prior, numerical_pass = check$numerical_pass,
        beta = median(beta), beta_lo = quantile(beta, .025), beta_hi = quantile(beta, .975),
        delta = median(delta), delta_lo = quantile(delta, .025), delta_hi = quantile(delta, .975),
        BF10_beta = bf10(beta, sd_prior), BF10_delta = bf10(delta, sd_prior),
        BF10_feedback = joint_bf10(beta, delta, sd_prior),
        BF10_half_bw = joint_bf10(beta, delta, sd_prior, .5),
        BF10_double_bw = joint_bf10(beta, delta, sd_prior, 2)
      )
      rm(fit)
      gc()
    }
  }
  table <- bind_rows(results)
  write.csv(table, file.path(folder, "sensitivity.csv"), row.names = FALSE)
  plot <- ggplot2::ggplot(table, ggplot2::aes(sd_prior, BF10_feedback)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(~model, scales = "free_x") +
    ggplot2::labs(x = "Prior SD for feedback and interaction", y = "Joint BF10")
  ggplot2::ggsave(file.path(folder, "feedback_BF.png"), plot, width = 6, height = 3)
  if (any(!table$numerical_pass))
    warning("Check flagged fits before interpreting estimates and Bayes factors.")
  table
}
