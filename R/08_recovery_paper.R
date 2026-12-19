# Course workflow: tutorials/08-eyewitness-solutions.html:
# mcmc_recover_hist(), mcmc_trace(); rank plots as in project diagnostics.
source("R/05_plot_recovery.R")
library(ggplot2)
out <- "reports/fit_review"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (m in c("M1","M2")) {
 for (s in df_settings$scenario) {
  saved <- load_recovery(m,s)
  draws <- saved$fit$draws(names(saved$true))
  stem <- file.path(out,paste(m,s,sep="_"))
  p <- mcmc_recover_hist(draws,true=unname(saved$true),bins=30)+ggtitle(paste(m,s))+theme(legend.position="bottom")
  ggsave(paste0(stem,"_recovery.png"),p,width=10,height=8,dpi=200)
  ggsave(paste0(stem,"_trace.png"),mcmc_trace(draws),width=12,height=10,dpi=120)
  ggsave(paste0(stem,"_rank.png"),mcmc_rank_overlay(draws),width=12,height=10,dpi=120)
 }
}
# Week 8 recovery histograms for the paper. Keep the full plots above for review.
dir.create("figures", showWarnings=FALSE)
settings <- c("Reference", "Smaller effect", "Greater overlap", "Fewer lapses")
for (model in c("M1", "M2")) {
  png(file.path("figures", paste0("recovery_", model, ".png")),
      width=3.5, height=3.65, units="in", res=350)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(4,1)))
  for (j in seq_along(settings)) {
    saved <- load_recovery(model, df_settings$scenario[j])
    pars <- if (model=="M1") c("beta_L","delta_L","tau_u","tau_v") else c("beta_S","delta_S","tau_u","tau_v")
    draws <- saved$fit$draws(pars, format="matrix")
    stopifnot(identical(colnames(draws), pars))
    colnames(draws) <- sub("_([A-Za-z])$", "[\\1]", pars)
    p <- mcmc_recover_hist(draws, true=unname(saved$true[pars]), bins=25,
        facet_args=list(nrow=1, labeller=label_parsed)) +
      scale_x_continuous(breaks=function(x) signif(x[1]+c(.2,.8)*diff(x), 2)) +
      ggtitle(paste(model, settings[j])) +
      theme(legend.position="none", plot.title=element_text(size=8,margin=margin(0)),
            strip.text=element_text(size=8,margin=margin(0)),
            axis.text.x=element_text(size=6), plot.margin=margin(2,5,2,5))
    print(p, vp=grid::viewport(layout.pos.row=j, layout.pos.col=1))
  }
  dev.off()
}
