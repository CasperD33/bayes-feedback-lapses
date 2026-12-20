# Module 10.3: predict one retained RT for an already observed participant.
# Rscript R/10_cross_validation.R  (no Stan sampling)
source("R/06_prior_sensitivity.R")
library(loo)
cv_dir <- "fits/cross_validation"
dir.create(cv_dir, recursive=TRUE, showWarnings=FALSE)

# The original CSVs also contain predictions. Read only log_lik, one chain
# at a time, keeping columns in the original trial order.
original_ll <- function(model) {
  saved <- readRDS(file.path("fits",paste0("real_",model),"completed.rds"))
  stopifnot(identical(saved$data,data_real), identical(saved$subject_ids,subject_ids),
            identical(saved$source,readLines(paste0("stan/",model,".stan"))),
            length(unique(saved$csv_files))==4)
  x <- matrix(NA_real_,12000,data_real$N)
  for (i in 1:4) {
    lines <- readLines(saved$csv_files[i])
    lines <- lines[nzchar(lines) & !startsWith(lines,"#")]
    stopifnot(length(lines)==3001)
    cols <- paste0("log_lik.",seq_len(data_real$N))
    chain <- data.table::fread(text=paste(lines,collapse="\n"),select=cols,
                               header=TRUE,showProgress=FALSE)
    stopifnot(identical(names(chain),cols),nrow(chain)==3000)
    x[(i-1)*3000+1:3000,] <- as.matrix(chain)
    rm(lines,chain)
    gc()
  }
  x
}

# Same PSIS calculation as fit$loo(), in blocks to avoid holding several
# copies of 233 million entries. Each trial is scored once using all draws.
trial_loo <- function(x) {
  stopifnot(nrow(x)==12000,ncol(x)==data_real$N)
  id <- rep(1:4,each=3000)
  blocks <- split(seq_len(ncol(x)),ceiling(seq_len(ncol(x))/250))
  parts <- lapply(blocks,function(j) {
    ll <- x[,j,drop=FALSE]
    stopifnot(all(is.finite(ll)))
    eff <- relative_eff(exp(ll),chain_id=id,cores=1)
    loo(ll,r_eff=eff,cores=1)
  })
  # Recompute totals and SEs from all pointwise scores with loo's constructor.
  points <- do.call(rbind,lapply(parts,function(z) z$pointwise))
  diagnostics <- list(pareto_k=unlist(lapply(parts,pareto_k_values),use.names=FALSE),
                      n_eff=unlist(lapply(parts,function(z) z$diagnostics$n_eff),use.names=FALSE))
  loo:::importance_sampling_loo_object(pointwise=points,diagnostics=diagnostics,
      dims=dim(x),is_method="psis",is_object=NULL)
}

score_fit <- function(model,prior) {
  key <- paste(model,prior,sep="_")
  message(key)
  path <- file.path(cv_dir,paste0(key,".rds"))
  if (prior=="original") {
    cache <- file.path("fits",paste0("real_",model),"completed.rds")
    files <- c(cache,readRDS(cache)$csv_files)
  } else files <- file.path(folder,paste0(key,".rds"))
  stamp <- list(data=data_real,source=readLines(paste0("stan/",model,".stan")),
                width=widths[[prior]],files=file.info(files)[,c("size","mtime")])
  if (file.exists(path)) {
    old <- readRDS(path)
    if (identical(old$stamp,stamp)) return(old$score)
  }
  if (prior=="original") {
    x <- original_ll(model)
  } else {
    fit <- load_sensitivity(model,prior)
    x <- fit$draws("log_lik",format="matrix")
    stopifnot(identical(colnames(x),paste0("log_lik[",seq_len(data_real$N),"]")))
    rm(fit)
    gc()
  }
  score <- trial_loo(x)
  rm(x)
  gc()
  message("Maximum k = ",max(pareto_k_values(score)))
  saveRDS(list(stamp=stamp,score=score),path)
  score
}

compare_trials <- function() {
  results <- diagnostics <- list()
  for (p in c("original","narrow","wide")) {
    scores <- list()
    for (m in c("M1","M2")) {
      score <- score_fit(m,p)
      k <- pareto_k_values(score)
      stopifnot(length(k)==data_real$N,all(is.finite(k)))
      diagnostics[[paste(m,p)]] <- data.frame(model=m,prior=p,
        elpd=score$estimates["elpd_loo","Estimate"],se=score$estimates["elpd_loo","SE"],
        max_k=max(k),flagged=sum(k>.7))
      scores[[m]] <- score
      gc()
    }
    cmp <- as.data.frame(loo_compare(scores))
    if ("model" %in% names(cmp)) rownames(cmp) <- cmp$model
    # The course's paired difference, with a fixed M1 minus M2 direction.
    d <- scores$M1$pointwise[,"elpd_loo"] - scores$M2$pointwise[,"elpd_loo"]
    se <- sqrt(length(d))*sd(d)
    stopifnot(abs(sum(d)-(cmp["M1","elpd_diff"]-cmp["M2","elpd_diff"]))<1e-6,
              abs(se-max(cmp[,"se_diff"]))<1e-6)
    results[[p]] <- data.frame(prior=p,M1=cmp["M1","elpd_loo"],M2=cmp["M2","elpd_loo"],
      difference=sum(d),se=se)
  }
  tab <- bind_rows(results)
  diag <- bind_rows(diagnostics)
  dir.create("reports/results",recursive=TRUE,showWarnings=FALSE)
  write.csv(diag,"reports/results/pareto.csv",row.names=FALSE)
  write.csv(tab,"reports/results/comparison.csv",row.names=FALSE)
  print(diag)
  if (any(diag$flagged>0)) warning("Unreliable PSIS points: check moment matching or K-fold before interpreting.")
  tab
}

if (sys.nframe()==0L) print(compare_trials())
