# Fit M1 or M2 to the observed Experiment 2 RTs.
# From the repository root:
#   Rscript R/07_fit_real_data.R M1
#   Rscript R/07_fit_real_data.R M2
# Or source this file, then call run_real_data("M1").
# Sourcing alone does not start sampling. A completed matching fit is reused.
#
# Reference workflow: ../sources/tutorials/06-hierarchical.html
# (data_eeg, model_vi, fit_vi), with diagnostic plots as in 03-stan.html.

# 1. Prepare observed data and reuse the established sampling helpers

# This sources 01_prepare_data.R and defines recovery_init() and inspect_m1().
# No recovery simulation or fitting is called here; df_rt contains observed RTs.
source("R/04_parameter_recovery.R")

# As in the hierarchical tutorial, map subject IDs to consecutive Stan indices.
# Keep the row order: each RT must match its participant and predictor values.
subject_ids <- sort(unique(df_rt$subject))
data_real <- list(
  N = nrow(df_rt),
  N_subj = length(subject_ids),
  subj = match(df_rt$subject, subject_ids),
  F = df_rt$feedback,
  G = df_rt$goal,
  B = df_rt$c_block,
  rt = df_rt$rt
)

stopifnot(
  data_real$N > 0,
  !anyNA(as.data.frame(data_real[c("subj", "F", "G", "B", "rt")])),
  all(is.finite(data_real$rt)),
  all(data_real$rt >= 200 & data_real$rt <= 3000),
  all(data_real$F %in% c(-0.5, 0.5)),
  all(data_real$G %in% c(-0.5, 0.5))
)

# 2. Fit one model, or load its completed fit

run_real_data <- function(model = "M1") {
  stopifnot(length(model) == 1, model %in% c("M1", "M2"))

  stan_file <- file.path("stan", paste0(model, ".stan"))
  stan_source <- readLines(stan_file)
  run_dir <- file.path("fits", paste0("real_", model))
  cache <- file.path(run_dir, "completed.rds")

  if (file.exists(cache)) {
    saved <- readRDS(cache)

    # Prevent reuse after changes to the observed data or model specification.
    stopifnot(
      identical(saved$data, data_real),
      identical(saved$subject_ids, subject_ids),
      identical(saved$source, stan_source),
      length(saved$csv_files) == 4,
      all(file.exists(saved$csv_files))
    )
    fit_real <- as_cmdstan_fit(saved$csv_files)
  } else {
    # Separate directories preserve recovery fits and any interrupted real runs.
    output_dir <- file.path(
      run_dir, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%OS6"))
    )
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    # Tutorial sequence: compile -> sample -> summarize.
    # Match the recovery settings to start; assess adequacy using diagnostics.
    model_real <- cmdstan_model(stan_file)
    fit_real <- model_real$sample(
      data = data_real,
      init = recovery_init(model, data_real$N_subj),
      seed = 456,
      chains = 4,
      parallel_chains = 4,
      iter_warmup = 1000,
      iter_sampling = 3000,
      adapt_delta = 0.95,
      max_treedepth = 10,
      refresh = 50,
      output_dir = output_dir
    )

    stopifnot(
      length(fit_real$return_codes()) == 4,
      all(fit_real$return_codes() == 0)
    )

    # Keep persistent chain files, including log_lik and rt_pred for later
    # model comparison and posterior predictive checks. Cache paths, not draws.
    saveRDS(
      list(
        data = data_real,
        subject_ids = subject_ids,
        source = stan_source,
        csv_files = normalizePath(fit_real$output_files())
      ),
      cache
    )
  }

  # 3. Check all fitted parameters and save JPG plots for visual review

  # Despite its historical name, inspect_m1() supports both M1 and M2.
  assessment <- inspect_m1(fit_real, file.path(run_dir, "diagnostics"), model)
  saveRDS(assessment, file.path(run_dir, "diagnostics", "assessment.rds"))

  if (!assessment$numerical_pass) {
    warning(model, ": numerical diagnostic thresholds missed; review before interpretation.")
  }

  # Numerical checks do not replace reviewing trace/rank plots or targeted PPCs.
  invisible(fit_real)
}

# 4. Command-line entry point (sourcing only defines data and functions)

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1) stop("Usage: Rscript R/07_fit_real_data.R [M1|M2]")
  run_real_data(if (length(args)) args[1] else "M1")
}

# Run in R from the project root (replace M1 with M2 for the other model):
# source("R/07_fit_real_data.R")
# fit_M1 <- run_real_data("M1")
# Reuses a matching saved fit and regenerates diagnostic JPGs; otherwise fits it.

# Step 6. Called from 09 after reading the saved chains.
# Module 6: transform each draw before summarizing across draws.
feedback_effects <- function(model, x) {
  design <- unique(data.frame(id=data_real$subj, G=data_real$G, B=data_real$B))
  results <- list()
  for (g in c(-.5,.5)) {
    rows <- design[design$G==g,]
    ids <- unique(rows$id)
    effect <- numeric(nrow(x))
    for (id in ids) {
      blocks <- rows$B[rows$id==id]
      for (b in blocks) {
        if (model=="M1") {
          base <- qlogis(x[,"p_0"]) + x[,paste0("u.",id)] + g*x[,"a_G"] + b*x[,"a_B"]
          d <- x[,"beta_L"] + g*x[,"delta_L"]
          change <- 100*(plogis(base+d/2)-plogis(base-d/2))
        } else {
          base <- x[,"alpha"] + x[,paste0("v.",id)] + g*x[,"m_G"] + b*x[,"m_B"]
          d <- x[,"beta_S"] + g*x[,"delta_S"]
          change <- exp(base+d/2)-exp(base-d/2)
        }
        effect <- effect + change / length(blocks) / length(ids)
      }
    }
    results[[as.character(g)]] <- data.frame(model,goal=g,median=median(effect),
      lower=quantile(effect,.025),upper=quantile(effect,.975))
  }
  bind_rows(results)
}
