# Supplementary Fig 7 (consolidated 2026-10-22; was main Fig 7c-d): robustness of the breakpoint concentration.
# (a) within-cohort odds ratios across data subsets, source databases and species, with the adjusted mixed model
# (b) persistent errors when CLSI and EUCAST interpretations of the same MIC agree or disagree
# Panels drawn by R/panels_error_floor.R (pc, pd). Random CV.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e7 <- get_panels("R/panels_error_floor.R")
fig <- (free(e7$pc) | e7$pd) + plot_layout(widths = c(1.2, 1)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = e7$pc, b = e7$pd), "build/supp/figS_breakpoint_robustness", "FigS_breakpoint_robustness",
            width = 180, height = 110, panel_sizes = list(a = c(95, 110), b = c(85, 110)))
cat("saved\n")
