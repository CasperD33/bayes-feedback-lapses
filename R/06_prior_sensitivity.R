# Step 5. From the project root:
# source("R/06_prior_sensitivity.R")  # no sampling
# run_sensitivity("M1", "narrow")    # one fit
# run_all_sensitivity()              # four fits, skipping saved ones
# compare_sensitivity()              # requires loo and polspline (Module 10)
if (dir.exists("fits/R-library")) .libPaths(c("fits/R-library", .libPaths()))
source("R/07_fit_real_data.R")

# As in Homework 6, pass prior SDs as Stan data. Vary the two feedback
# terms together because either can change a goal-specific contrast.
# The shared lapse priors stay fixed to isolate feedback prior sensitivity.
widths <- c(narrow = 0.5, original = 1, wide = 2)
baseline_sd <- c(M1 = 0.5, M2 = 0.075)
folder <- "fits/sensitivity"

# Make a copy so the original Stan files still match the saved real fits.
# Keep log_lik for LOO. Omit the large rt_pred output for these refits.
sensitivity_code <- function(model) {
  code <- readLines(file.path("stan", paste0(model, ".stan")))
  code <- code[seq_len(match("generated quantities {", code) - 1)]
  code[code == "data {"] <- "data {\n  real<lower=0> feedback_sd;"
  terms <- grep("normal_lpdf[(](beta|delta)_", code)
  old <- paste0(", ", baseline_sd[[model]], ");")
  stopifnot(length(terms) == 2, all(endsWith(code[terms], old)))
  code[terms] <- sub(old, ", feedback_sd);", code[terms], fixed = TRUE)
  code
}

run_sensitivity <- function(model, prior) {
  stopifnot(model %in% names(baseline_sd), prior %in% c("narrow", "wide"))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(folder, paste0(model, "_", prior, ".rds"))
  code <- sensitivity_code(model)
  inputs <- c(data_real, list(feedback_sd = baseline_sd[[model]] * widths[[prior]]))
  if (file.exists(path)) {
    saved <- readRDS(path)
    stopifnot(identical(saved$data, inputs), identical(saved$code, code))
    return(invisible(saved$fit))
  }

  file <- file.path(folder, paste0(model, ".stan"))
  writeLines(code, file)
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
            identical(saved$code, sensitivity_code(model)))
  saved$fit
}

# Module 10.2: Savage-Dickey BF10 = prior density / posterior density at zero.
# Each individual test leaves the other coefficient free.
bf10 <- function(x, sd_prior) {
  dnorm(0, 0, sd_prior) / polspline::dlogspline(0, polspline::logspline(x))
}

# Removing feedback entirely requires beta AND delta to be zero.
# Extend the tutorial to a joint density with Gaussian kernels on paired draws.
# Compare bandwidths: unstable ratios or sparse draws near zero need review.
joint_bf10 <- function(beta, delta, sd_prior, scale = 1) {
  a <- dnorm(beta, 0, scale * bw.nrd0(beta))
  b <- dnorm(delta, 0, scale * bw.nrd0(delta))
  dnorm(0, 0, sd_prior)^2 / mean(a * b)
}

compare_sensitivity <- function() {
  library(polspline)
  library(loo)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  results <- list()
  for (prior in names(widths)) {
    scores <- list()
    for (model in names(baseline_sd)) {
      fit <- load_sensitivity(model, prior)
      sd_prior <- baseline_sd[[model]] * widths[[prior]]
      pars <- if (model == "M1") c("beta_L", "delta_L") else c("beta_S", "delta_S")
      draws <- fit$draws(pars, format = "matrix")
      beta <- draws[, pars[1]]
      delta <- draws[, pars[2]]
      key <- paste(model, prior, sep = "_")
      check <- inspect_m1(fit, file.path(folder, key, "diagnostics"), model)
      # Module 10.3: predict one held-out trial of an existing participant.
      scores[[model]] <- fit$loo(cores = 1)
      k <- pareto_k_values(scores[[model]])
      results[[key]] <- data.frame(
        model, prior, sd_prior, numerical_pass = check$numerical_pass,
        max_k = max(k), k_above_07 = sum(k > 0.7),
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
    comparison <- loo_compare(scores)
    print(comparison)
    write.csv(comparison, file.path(folder, paste0("loo_", prior, ".csv")))
  }
  table <- bind_rows(results)
  write.csv(table, file.path(folder, "sensitivity.csv"), row.names = FALSE)
  plot <- ggplot2::ggplot(table, ggplot2::aes(sd_prior, BF10_feedback)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(~model, scales = "free_x") +
    ggplot2::labs(x = "Prior SD for feedback and interaction", y = "Joint BF10")
  ggplot2::ggsave(file.path(folder, "feedback_BF.png"), plot, width = 6, height = 3)
  if (any(!table$numerical_pass | table$max_k > .7))
    warning("Check flagged fits and Pareto k before interpreting comparisons.")
  table
}
