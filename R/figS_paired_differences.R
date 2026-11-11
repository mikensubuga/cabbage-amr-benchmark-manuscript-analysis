# Supplementary Fig 2 (consolidated 2026-10-22; was main Fig 3b): within-cohort F1-macro difference from unitigs.
# Panel and key drawn by R/panels_representation.R (pb, key_b); kept as a supplementary figure so the equivalence claim
# in the text can be checked against the paired data.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e3 <- get_panels("R/panels_representation.R")
fig <- e3$pb / e3$key_b + plot_layout(heights = c(1, 0.08))
save_figure(fig, list(), "build/supp/figS_paired_differences", "FigS_paired_differences", width = 180, height = 85)
cat("saved\n")
