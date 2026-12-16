# Post-process a completed M1 reference run; no sampling is performed.
# Rscript R/06_recover_m1_results.R [run_directory]
# With no argument, process the latest completed run saved by 05.

source("R/04_parameter_recovery.R")

# 1. Select the completed run and verify the simulated data against its metadata.
args <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(args)) args[1] else readRDS("fits/M1_reference_runs/latest.rds")

metadata <- readRDS(file.path(run_dir, "metadata.rds"))
sim <- simulate_recovery("M1", "reference")
stopifnot(identical(sim$data, metadata$data))

raw_files <- list.files(run_dir, pattern = "^M1-.*\\.csv$", full.names = TRUE)
stopifnot(length(raw_files) == metadata$settings$chains)

# 2. Keep parameter and sampler columns while dropping trial-level predictions
# and log likelihoods. Reading small chunks avoids the previous memory problem.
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

  stopifnot(!is.null(keep), count == expected_draws)
  cat(basename(source_file), count, "draws recovered\n")
}

# Apply the extraction to every chain; keep all saved posterior draws.
parameter_dir <- file.path(run_dir, "parameter_only")
dir.create(parameter_dir, showWarnings = FALSE)
files <- file.path(parameter_dir, basename(raw_files))

for (i in seq_along(raw_files)) {
  extract_parameters(raw_files[i], files[i], metadata$settings$iter_sampling)
}

# 3. Rebuild a smaller fitted object from the reduced chain CSVs.
fit <- as_cmdstan_fit(files)
fit$save_object(file.path(run_dir, "parameter_fit.rds"))

# 4. Save convergence summaries and diagnostic plots, then record runtime.
# Passing numerical checks still requires a visual review of the chains.
diag_dir <- file.path(run_dir, "recovered_diagnostics")
assessment <- inspect_m1(fit, diag_dir)
saveRDS(assessment, file.path(diag_dir, "assessment.rds"))

capture.output(fit$time(), file = file.path(diag_dir, "execution_time.txt"))
print(fit$time())
cat("NUMERICAL PASS:", assessment$numerical_pass, "\n")

# 5. Compare posterior medians and 95% credible intervals with the known truth.
# Stop if numerical checks fail, rather than interpreting unreliable estimates.
stopifnot(isTRUE(assessment$numerical_pass))

truth <- sim$true
draws <- fit$draws(names(truth), format = "matrix")
q <- t(apply(draws, 2, quantile, probs = c(.025, .5, .975)))

recovery <- data.frame(
  variable = rownames(q), true = unname(truth[rownames(q)]),
  median = q[, 2], lower = q[, 1], upper = q[, 3]
) |>
  mutate(
    median_error = median - true,
    contains_true = lower <= true & true <= upper
  )

write.csv(recovery, file.path(run_dir, "parameter_recovery.csv"), row.names = FALSE)

# 6. Plot each population parameter and its estimation error.
# Zero on the interval plot means the estimate equals the generating value.
plot_dir <- file.path(run_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

recovery_hist <- mcmc_recover_hist(draws, true = unname(truth[colnames(draws)]))
recovery_intervals <- ggplot2::ggplot(recovery, ggplot2::aes(x = variable, y = median - true)) +
  ggplot2::geom_hline(yintercept = 0, linetype = 2) +
  ggplot2::geom_linerange(ggplot2::aes(ymin = lower - true, ymax = upper - true)) +
  ggplot2::geom_point() +
  ggplot2::facet_wrap(~variable, scales = "free") +
  ggplot2::labs(x = NULL, y = "Posterior minus generating value (95% CrI)")

ggplot2::ggsave(file.path(plot_dir, "recovery_histograms.png"), recovery_hist,
  width = 12, height = 9, dpi = 300
)
ggplot2::ggsave(file.path(plot_dir, "recovery_intervals.png"), recovery_intervals,
  width = 12, height = 9, dpi = 300
)

print(recovery, row.names = FALSE)
