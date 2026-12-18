# Load, diagnose and plot saved recovery fits. Never starts sampling.
# Rscript R/05_plot_recovery.R M1 all
# Rscript R/05_plot_recovery.R both all
# Rscript R/05_plot_recovery.R M1 smaller_effect
# Rscript R/05_plot_recovery.R M2 reference
# With no arguments, process M1 reference.
# Can also be sourced to use load_recovery() and plot_recovery() interactively.

source("R/04_parameter_recovery.R")

# 1. Read saved chains without loading trial-level output into memory

# Stream small chunks; keep sampler columns and parameters, dropping only
# trial-level log likelihoods and RT predictions from these derived CSVs.
extract_parameters <- function(source_file, output_file, expected_draws) {
  input <- file(source_file, "r")
  on.exit(close(input), add = TRUE)
  output <- file(output_file, "w")
  on.exit(close(output), add = TRUE)

  keep <- NULL
  count <- 0L

  repeat {
    chunk <- readLines(input, n = 50L, warn = FALSE)
    if (!length(chunk)) break

    for (line in chunk) {
      if (startsWith(line, "#")) {
        writeLines(line, output)
        if (is.null(expected_draws) && grepl("^#\\s+num_samples\\s*=", line)) {
          expected_draws <- as.integer(sub("^#\\s+num_samples\\s*=\\s*([0-9]+).*",
            "\\1", line))
        }
      } else if (startsWith(line, "lp__,")) {
        columns <- strsplit(line, ",", fixed = TRUE)[[1]]
        keep <- !grepl("^(log_lik|rt_pred)\\.", columns)
        writeLines(paste(columns[keep], collapse = ","), output)
      } else if (nzchar(trimws(line))) {
        if (is.null(keep)) stop("Missing CSV header in ", source_file)
        values <- strsplit(line, ",", fixed = TRUE)[[1]]
        stopifnot(length(values) == length(keep))
        writeLines(paste(values[keep], collapse = ","), output)
        count <- count + 1L
      }
    }
  }

  # Reject incomplete extraction before a partial file becomes reusable.
  stopifnot(!is.null(keep), length(expected_draws) == 1, count == expected_draws)
  cat(basename(source_file), count, "draws recovered\n")
}


# 2. Reconstruct the fitted object and verify its generating data

load_recovery <- function(model = "M1", scenario = "reference", run_dir = NULL) {
  sim <- simulate_recovery(model, scenario)
  if (is.null(run_dir)) {
    run_dir <- file.path("fits", paste0("recovery_", model, "_", scenario))
  }

  # Support the completed-run cache and the earlier metadata-based layout.
  cache <- file.path(run_dir, "completed.rds")
  if (file.exists(cache)) {
    metadata <- readRDS(cache)
    raw_files <- metadata$csv_files
    expected_draws <- NULL
    stopifnot(identical(metadata$true, sim$true))
  } else {
    metadata_path <- file.path(run_dir, "metadata.rds")
    if (!file.exists(metadata_path)) stop("No completed fit found: ", run_dir)
    metadata <- readRDS(metadata_path)
    raw_files <- list.files(run_dir, pattern = paste0("^", model, "-.*\\.csv$"),
                            full.names = TRUE)
    stopifnot(length(raw_files) == metadata$settings$chains)
    expected_draws <- metadata$settings$iter_sampling
  }
  stopifnot(identical(metadata$data, sim$data),
            identical(metadata$source, readLines(file.path("stan", paste0(model, ".stan")))),
            length(raw_files) == 4, all(file.exists(raw_files)))

  # Reduced CSVs avoid loading trial-level predictions and likelihoods into RAM.
  parameter_dir <- file.path(run_dir, "parameter_only")
  dir.create(parameter_dir, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(parameter_dir, basename(raw_files))
  for (i in seq_along(raw_files)) {
    if (!file.exists(files[i])) {
      partial <- paste0(files[i], ".partial")
      extract_parameters(raw_files[i], partial, expected_draws)
      stopifnot(file.rename(partial, files[i]))
    }
  }
  fit <- as_cmdstan_fit(files)
  if (!is.null(expected_draws)) stopifnot(dim(fit$draws("p_0"))[1] == expected_draws)
  list(fit = fit, true = sim$true, run_dir = run_dir,
       model = model, scenario = scenario)
}

# 3. Assess sampling quality before interpreting parameter recovery

# Check every parameter numerically; export only recovery plots for the report.
plot_recovery <- function(saved, output_dir = file.path("fits", "recovery_summary",
                                                     paste0(saved$model, "_all"))) {
  fit <- saved$fit
  diag_dir <- file.path(saved$run_dir, "recovered_diagnostics")
  dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
  pars <- c(names(saved$true), "z_u", "z_v", "u", "v")
  tab <- fit$summary(pars)
  sampler <- fit$diagnostic_summary()

  # These thresholds match inspect_m1() in the recovery script.
  ok <- with(tab, is.finite(rhat) & rhat <= 1.01 &
               is.finite(ess_bulk) & ess_bulk >= 400 &
               is.finite(ess_tail) & ess_tail >= 400)
  passed <- all(ok) && all(sampler$num_divergent == 0) &&
    all(sampler$num_max_treedepth == 0) &&
    all(is.finite(sampler$ebfmi) & sampler$ebfmi > .3)
  write.csv(tab, file.path(diag_dir, "parameters.csv"), row.names = FALSE)
  write.csv(tab[!ok, ], file.path(diag_dir, "failed_parameters.csv"), row.names = FALSE)
  saveRDS(list(numerical_pass = passed, visual_pass = FALSE,
               summary = tab, diagnostics = sampler),
          file.path(diag_dir, "assessment.rds"))
  diagnostic <- data.frame(
    model = saved$model, scenario = saved$scenario,
    max_rhat = max(tab$rhat), min_ess_bulk = min(tab$ess_bulk),
    min_ess_tail = min(tab$ess_tail), divergences = sum(sampler$num_divergent),
    treedepth_hits = sum(sampler$num_max_treedepth),
    min_ebfmi = min(sampler$ebfmi), numerical_pass = passed,
    flagged_parameters = paste(tab$variable[!ok], collapse = "; "),
    visual_review = "pending")
  write.csv(diagnostic, file.path(diag_dir, "summary.csv"), row.names = FALSE)

  print(diagnostic, row.names = FALSE)
  if (!passed) {
    warning(saved$model, " ", saved$scenario,
            ": diagnostic thresholds missed; recovery plots marked for review.")
  }

  # Restrict recovery plots to population parameters with known true values.
  truth <- saved$true
  population_draws <- fit$draws(names(truth), format = "matrix")
  # Same recovery histogram as the Week 8 tutorial, one parameter per PNG.
  # Group report figures into one folder per scenario.
  plot_dir <- file.path(output_dir, "plots", saved$scenario)
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  for (parameter in names(truth)) {
    histogram <- mcmc_recover_hist(population_draws[, parameter, drop = FALSE],
      true = unname(truth[parameter]), bins = 30) +
      ggplot2::labs(title = paste(saved$model, saved$scenario, parameter),
                    subtitle = if (passed) "Posterior distribution and generating value"
                      else "Provisional: convergence diagnostics require review") +
      ggplot2::theme(legend.text = ggplot2::element_text(size = 7),
                    legend.title = ggplot2::element_text(size = 8),
                    legend.key.size = grid::unit(0.3, "cm"),
                    legend.spacing.x = grid::unit(0.1, "cm"))
    ggplot2::ggsave(file.path(plot_dir,
      paste0(saved$model, "_", saved$scenario, "_", parameter, ".jpg")),
      histogram, width = 6, height = 4, dpi = 300, quality = 95, bg = "white")
  }

  # Each column is a parameter: summarize its posterior median and 95% interval.
  q <- t(apply(population_draws, 2, quantile, probs = c(.025, .5, .975)))
  recovery <- data.frame(
    model = saved$model, scenario = saved$scenario, variable = rownames(q),
    true = unname(truth[rownames(q)]), median = q[, 2],
    lower = q[, 1], upper = q[, 3], row.names = NULL)
  recovery$numerical_pass <- passed
  recovery$median_error <- recovery$median - recovery$true
  recovery$contains_true <- with(recovery, lower <= true & true <= upper)
  write.csv(recovery, file.path(saved$run_dir, "parameter_recovery.csv"), row.names = FALSE)
  list(diagnostic = diagnostic, recovery = recovery)
}

# 4. Combine scenario results into report tables

# Save the report tables alongside the individual recovery JPGs.
save_recovery_summary <- function(results, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  diagnostics <- bind_rows(lapply(results, function(x) x$diagnostic))
  recovery <- bind_rows(lapply(results, function(x) x$recovery))
  if (nrow(diagnostics))
    write.csv(diagnostics, file.path(output_dir, "diagnostics.csv"), row.names = FALSE)
  if (!nrow(recovery)) return(invisible(NULL))
  write.csv(recovery, file.path(output_dir, "recovery.csv"), row.names = FALSE)
  invisible(recovery)
}

# 5. Command-line entry point

# This block runs with Rscript; sourcing the file only defines the functions.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  model <- if (length(args)) args[1] else "M1"
  scenario <- if (length(args) >= 2) args[2] else "reference"
  models <- if (model == "both") c("M1", "M2") else model
  scenarios <- if (scenario == "all") df_settings$scenario else scenario
  output_dir <- file.path("fits", "recovery_summary", paste(model, scenario, sep = "_"))
  results <- list()
  for (m in models) for (s in scenarios) {
    cat("Processing", m, s, "\n")
    result <- tryCatch(plot_recovery(load_recovery(m, s), output_dir),
      error = function(e) {
        warning(m, " ", s, ": ", conditionMessage(e))
        list(diagnostic = data.frame(model = m, scenario = s,
                                     error = conditionMessage(e)), recovery = NULL)
      })
    results[[paste(m, s)]] <- result
  }
  save_recovery_summary(results, output_dir)
}

# Run in R from the project root to plot a saved recovery fit:
# source("R/05_plot_recovery.R")
# result <- plot_recovery(load_recovery("M1", "reference"))
# Or run in the terminal for all saved M1 scenarios (replace M1 with M2):
# Rscript R/05_plot_recovery.R M1 all
