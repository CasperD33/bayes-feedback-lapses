# Run from the project root. Step 3 quantiles and Module 10 replicated summaries.
source("R/07_fit_real_data.R")
library(ggplot2)
out <- "reports/results"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
probs <- c(.1,.3,.5,.7,.9)
groups <- expand.grid(F=c(-.5,.5), G=c(-.5,.5))
subjects <- split(seq_len(data_real$N), data_real$subj)

# Each row is a dataset. Interpolate adjacent order statistics just as
# quantile(type=7) does, processing many draws together for speed.
group_quantiles <- function(rt) {
  result <- matrix(0, nrow(rt), 20)
  for (g in 1:4) {
    ids <- unique(data_real$subj[data_real$F==groups$F[g] & data_real$G==groups$G[g]])
    for (id in ids) {
      x <- rt[, subjects[[id]], drop=FALSE]
      for (j in seq_along(probs)) {
        h <- 1 + (ncol(x)-1)*probs[j]
        lower <- matrixStats::rowOrderStats(x, which=floor(h))
        upper <- matrixStats::rowOrderStats(x, which=ceiling(h))
        k <- 5*(g-1)+j
        result[,k] <- result[,k] + (lower+(h-floor(h))*(upper-lower))/length(ids)
      }
    }
  }
  result
}

# Read 200 rows at a time instead of loading the multi-GB Stan output.
read_chain <- function(path) {
  con <- file(path,"r")
  on.exit(close(con))
  header <- readLines(con,1)
  while (startsWith(header,"#")) header <- readLines(con,1)
  names_csv <- strsplit(header,",",fixed=TRUE)[[1]]
  pred <- grep("^rt_pred[.]",names_csv)
  stopifnot(identical(names_csv[pred],paste0("rt_pred.",seq_len(data_real$N))))
  keep <- which(!startsWith(names_csv,"log_lik."))
  summaries <- params <- list()
  repeat {
    lines <- readLines(con,200)
    if (!length(lines)) break
    lines <- lines[nzchar(lines) & !startsWith(lines,"#")]
    if (!length(lines)) next
    x <- as.matrix(data.table::fread(text=paste(lines,collapse="\n"),header=FALSE,
                                     select=keep,showProgress=FALSE))
    colnames(x) <- names_csv[keep]
    rt <- x[,names_csv[pred]]
    stopifnot(all(rt>=200 & rt<=3000))
    i <- length(params)+1
    summaries[[i]] <- group_quantiles(rt)
    params[[i]] <- x[,!startsWith(colnames(x),"rt_pred.")]
  }
  draws <- do.call(rbind,params)
  stopifnot(nrow(draws)==3000)
  list(draws=draws,quantiles=do.call(rbind,summaries))
}

for (m in c("M1","M2")) {
  saved <- readRDS(file.path("fits",paste0("real_",m),"completed.rds"))
  stopifnot(identical(saved$data,data_real),identical(saved$subject_ids,subject_ids),
            identical(saved$source,readLines(paste0("stan/",m,".stan"))),
            length(unique(saved$csv_files))==4)
  for (i in 1:4) {
    message(m," chain ",i)
    chain <- read_chain(saved$csv_files[i])
    saveRDS(chain,file.path(out,paste0(m,"_",i,".rds")),compress=FALSE)
  }
}

# Compare observed and replicated data with the exact same statistic.
contrast <- function(x) x[,c(6:10,16:20),drop=FALSE]-x[,c(1:5,11:15),drop=FALSE]
obs <- group_quantiles(matrix(data_real$rt,nrow=1))
observed <- as.numeric(contrast(obs))
stopifnot(all(round(observed[c(1,5,6,10)],1)==c(-12.8,-22.5,-10.6,-42.4)))
print(observed)
summary_rows <- function(x,truth) {
  q <- t(apply(x,2,quantile,c(.025,.5,.975)))
  data.frame(observed=as.numeric(truth),lower=q[,1],median=q[,2],upper=q[,3],
             outside=as.numeric(truth)<q[,1] | as.numeric(truth)>q[,3])
}
effects <- checks <- group_checks <- lines_rep <- list()
set.seed(123)
for (m in c("M1","M2")) {
  chains <- lapply(1:4,function(i) readRDS(file.path(out,paste0(m,"_",i,".rds"))))
  x <- do.call(rbind,lapply(chains,"[[","draws"))
  y <- do.call(rbind,lapply(chains,"[[","quantiles"))
  stopifnot(nrow(x)==12000,nrow(y)==12000,sum(x[,"divergent__"])==0)
  effects[[m]] <- feedback_effects(m,x)
  group_checks[[m]] <- data.frame(model=m,groups[rep(1:4,each=5),],prob=rep(probs,4),
                                  summary_rows(y,obs))
  differences <- contrast(y)
  checks[[m]] <- data.frame(model=m,goal=rep(c("No specific goal","300 ms goal"),each=5),
                            prob=rep(probs,2),summary_rows(differences,observed))
  # Module 10: plot 100 replicated datasets, summarize all 12,000.
  rows <- sample(nrow(y),100)
  lines_rep[[m]] <- data.frame(checks[[m]][rep(1:10,100),1:3],
    draw=rep(1:100,each=10),difference=as.vector(t(differences[rows,])))
}
checks <- bind_rows(checks)
lines_rep <- bind_rows(lines_rep)
write.csv(bind_rows(effects),file.path(out,"effects.csv"),row.names=FALSE)
write.csv(checks,file.path(out,"contrasts.csv"),row.names=FALSE)
write.csv(bind_rows(group_checks),file.path(out,"groups.csv"),row.names=FALSE)
for_plot <- function(x) {
  x$goal <- factor(x$goal,levels=c("No specific goal","300 ms goal"))
  x
}
p <- ggplot(for_plot(lines_rep),aes(prob,difference)) +
  geom_hline(yintercept=0,linetype=2,linewidth=.3) +
  geom_line(aes(group=draw),colour="grey45",alpha=.14,linewidth=.25) +
  geom_line(data=for_plot(checks),aes(y=observed),colour="#3b7ea1") +
  geom_point(data=for_plot(checks),aes(y=observed),colour="#3b7ea1",size=1.3) +
  facet_grid(model ~ goal) + scale_x_continuous(breaks=probs) +
  labs(x="RT quantile",y="Feedback minus no feedback (ms)") +
  theme_bw(base_size=8)
dir.create("figures",showWarnings=FALSE)
ggsave("figures/posterior_predictive.png",p,width=3.45,height=2.85,dpi=350)
