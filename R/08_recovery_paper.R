# Tutorial 08 (eyewitness solutions): recovery histograms and trace plots.
# Tutorial 10.2: collect one result per setting with seq_along() and a list.
source("R/05_plot_recovery.R")
library(ggplot2)

out <- "reports/fit_review"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
settings <- c("Reference", "Smaller effect", "Greater overlap", "Fewer lapses")

for (model in c("M1", "M2")) {
  effects <- if (model == "M1") c("beta_L", "delta_L") else c("beta_S", "delta_S")
  pars <- c(effects, "tau_u", "tau_v")
  panels <- list()

  for (j in seq_along(settings)) {
    scenario <- df_settings$scenario[j]
    saved <- load_recovery(model, scenario)
    draws <- saved$fit$draws(names(saved$true))

    # Review all population parameters, keeping the chains separate.
    stem <- file.path(out, paste(model, scenario, sep = "_"))
    recovery <- mcmc_recover_hist(draws, true = unname(saved$true), bins = 30) +
      ggtitle(paste(model, scenario)) + theme(legend.position = "bottom")
    ggsave(paste0(stem, "_recovery.png"), recovery, width = 10, height = 8, dpi = 200)
    ggsave(paste0(stem, "_trace.png"), mcmc_trace(draws), width = 12, height = 10, dpi = 120)
    ggsave(paste0(stem, "_rank.png"), mcmc_rank_overlay(draws), width = 12, height = 10, dpi = 120)

    # Keep only the feedback terms and participant SDs for the paper.
    draws <- saved$fit$draws(pars, format = "matrix")
    stopifnot(identical(colnames(draws), pars))
    colnames(draws) <- sub("_([A-Za-z])$", "[\\1]", pars)
    panels[[j]] <- mcmc_recover_hist(draws, true = unname(saved$true[pars]), bins = 25,
        facet_args = list(nrow = 1, labeller = label_parsed)) +
      scale_x_continuous(breaks = function(x) signif(x[1] + c(.2, .8) * diff(x), 2)) +
      ggtitle(paste(model, settings[j])) +
      theme(legend.position = "none", plot.title = element_text(size = 8, margin = margin(0)),
            strip.text = element_text(size = 8, margin = margin(0)),
            axis.text.x = element_text(size = 6), plot.margin = margin(2, 5, 2, 5))
  }

  png(file.path("figures", paste0("recovery_", model, ".png")),
      width = 3.5, height = 3.65, units = "in", res = 350)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(4, 1)))
  for (j in seq_along(panels)) {
    print(panels[[j]], vp = grid::viewport(layout.pos.row = j, layout.pos.col = 1))
  }
  dev.off()
}
