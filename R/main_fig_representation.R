# Main Fig 3 (consolidated 2026-10-22): representations must match the resistance mechanism.
# Panels are drawn by the content scripts and composed here (R/_panels.R reads each script up to its `fig <- ` line):
# (a) F1-macro by representation x genetic basis x CV scheme, LightGBM     <- R/panels_representation.R pa
# (b) random vs strain-grouped CV, all 16 configurations (drop on unseen strains) <- R/panels_lineage.R pa
# (c) LightGBM training time per fold                                      <- R/panels_representation.R pc
# (d) known determinants recovered by Kover, by representation             <- R/panels_lineage.R pf
# The old 3b (paired differences from unitigs) is Supplementary Fig. 2 (R/figS_paired_differences.R).
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e3 <- get_panels("R/panels_representation.R"); e4 <- get_panels("R/panels_lineage.R")
pa <- e3$pa; pb <- e4$pa; pc <- e3$pc; pd <- e4$pf
fig <- free(pa) / free(pb) / free(pc) / free(pd) +
  plot_layout(heights = c(1.25, 1.15, 0.36, 0.78)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc, d = pd), "build/main_representation", "Fig_representation",
            width = 180, height = 247,
            panel_sizes = list(a = c(180, 85), b = c(180, 80), c = c(180, 30), d = c(180, 60)))
cat("saved\n")
