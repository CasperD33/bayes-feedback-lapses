# Fit M1 to the reference simulation. Always preserve previous runs.
# From the project root: Rscript R/05_m1_reference_long_run.R
# Post-process the printed run directory with R/06_recover_m1_results.R.

source("R/04_parameter_recovery.R")

# 1. Generate the reference dataset and starting values using fixed seeds.
sim <- simulate_recovery("M1", "reference")
init <- recovery_init("M1", sim$data$N_subj)

# 2. Run four chains with longer sampling to improve effective sample sizes.
# Keep the seed and sampler controls fixed for comparison with previous runs.
settings <- list(
  seed = 456, chains = 4, parallel_chains = 4,
  iter_warmup = 1000, iter_sampling = 3000,
  adapt_delta = .95, max_treedepth = 10, refresh = 50
)

# 3. Create a new folder for this run so earlier chain outputs are preserved.
root <- "fits/M1_reference_runs"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
run_dir <- file.path(root, paste0("runs_", format(Sys.time(), "%Y%m%d_%H%M%OS6")))
dir.create(run_dir)

# Save the inputs and settings needed to identify and reproduce this run.
metadata <- list(
  source = readLines("stan/M1.stan"), data = sim$data,
  settings = settings, init = init,
  cmdstan_version = as.character(cmdstan_version())
)

saveRDS(metadata, file.path(run_dir, "metadata.rds"))

cat("Saving chain outputs to:", run_dir, "\n")

# 4. Compile M1 and fit it to the simulated RTs. This is the long-running step.
# CmdStan writes each chain directly to a CSV in the new run folder.
model <- cmdstan_model("stan/M1.stan")
fit <- model$sample(
  data = sim$data, init = init, output_dir = run_dir,
  seed = settings$seed, chains = settings$chains,
  parallel_chains = settings$parallel_chains,
  iter_warmup = settings$iter_warmup, iter_sampling = settings$iter_sampling,
  adapt_delta = settings$adapt_delta, max_treedepth = settings$max_treedepth,
  refresh = settings$refresh
)

# 5. Record the completed run for later analysis in 06.
# Raw chain CSVs hold the draws; 06 builds the smaller parameter-only object.
stopifnot(fit$num_chains() == 4)
saveRDS(run_dir, file.path(root, "latest.rds"))

cat(
  "Sampling complete. Post-process with:\nRscript R/06_recover_m1_results.R",
  run_dir, "\n"
)
