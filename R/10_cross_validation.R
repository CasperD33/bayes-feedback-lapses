# Module 10.3: predict one retained RT for an already observed participant.
# Rscript R/10_cross_validation.R  (no Stan sampling)
source("R/06_prior_sensitivity.R")
library(loo)
cv_dir <- "fits/cross_validation"
dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)

score_fit <- function(model, prior) {
  key <- paste(model, prior, sep = "_")
  message(key)
  path <- file.path(cv_dir, paste0(key, ".rds"))
  if (prior == "original") {
    cache <- file.path("fits", paste0("real_", model), "completed.rds")
    saved <- readRDS(cache)
    files <- c(cache, saved$csv_files)
  } else files <- file.path(folder, paste0(key, ".rds"))
  stamp <- list(data = data_real, source = readLines(paste0("stan/", model, ".stan")),
                width = widths[[prior]], files = file.info(files)[, c("size", "mtime")])
  if (file.exists(path)) {
    old <- readRDS(path)
    if (identical(old$stamp, stamp) && !is.null(old$score)) return(old$score)
  }

  # Tutorial 10.3. Load one fit at a time to limit peak memory.
  gc()
  fit <- load_sensitivity(model, prior)
  score <- fit$loo(cores = 1)
  saveRDS(list(stamp = stamp, score = score), path)
  score
}

compare_trials <- function() {
  results <- diagnostics <- list()
  for (p in c("original", "narrow", "wide")) {
    scores <- list()
    for (m in c("M1", "M2")) {
      score <- score_fit(m, p)
      scores[[m]] <- score
      k <- pareto_k_values(score)
      diagnostics[[paste(m, p)]] <- data.frame(
        model = m, prior = p,
        elpd = score$estimates["elpd_loo", "Estimate"],
        se = score$estimates["elpd_loo", "SE"],
        max_k = max(k), flagged = sum(k > .7))
    }

    # loo_compare ranks the models. Keep M1 minus M2 for every prior.
    cmp <- as.data.frame(loo_compare(scores))
    if ("model" %in% names(cmp)) rownames(cmp) <- cmp$model
    results[[p]] <- data.frame(
      prior = p, M1 = cmp["M1", "elpd_loo"], M2 = cmp["M2", "elpd_loo"],
      difference = cmp["M1", "elpd_diff"] - cmp["M2", "elpd_diff"],
      se = cmp[2, "se_diff"])
  }
  tab <- bind_rows(results)
  diag <- bind_rows(diagnostics)
  dir.create("reports/results", recursive = TRUE, showWarnings = FALSE)
  write.csv(diag, "reports/results/pareto.csv", row.names = FALSE)
  write.csv(tab, "reports/results/comparison.csv", row.names = FALSE)
  print(diag)
  if (any(diag$flagged > 0)) warning("Unreliable PSIS points: check moment matching or K-fold before interpreting.")
  tab
}

if (sys.nframe() == 0L) print(compare_trials())
