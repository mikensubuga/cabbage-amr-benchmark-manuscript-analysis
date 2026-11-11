# Main Fig 6 (consolidated 2026-10-22): few cohorts meet clinical targets; persistent errors sit at the breakpoint.
# (a) VME vs ME per cohort <- R/panels_clinical.R pa     (b) thresholds and the combination rule <- R/panels_clinical.R pb
# (c) M. tuberculosis vs WHO targets <- R/panels_clinical.R pd
# (d) errors by MIC position <- R/panels_error_floor.R pa  (e) scored against four label sets <- pb  (f) determinants <- pe
# Moved out: old 6c (VME vs resistant isolates) -> Fig 7c; old 7c, 7d -> Supp Fig 7 (R/figS_breakpoint_robustness.R).
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e6 <- get_panels("R/panels_clinical.R"); e7 <- get_panels("R/panels_error_floor.R")
leg1 <- theme(legend.position = "bottom", legend.key.height = unit(2.6, "mm"), legend.key.width = unit(4, "mm"),
              legend.text = element_text(size = 5.6), legend.title = element_text(size = 5.6, face = "bold"),
              axis.title = element_text(size = 6.5))
# a: legend below; inset counts shortened to two lines and moved into headroom above 100% VME so they cover no points
pa <- e6$pa + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
it <- which(sapply(pa$layers, function(l) inherits(l$geom, "GeomText")))
pa$layers[[it]]$data <- transform(pa$layers[[it]]$data, lab = vapply(strsplit(lab, "\n"), function(l)
  paste0(l[1], "  ·  ", l[2], "\n", l[3], "  ·  ", l[4]), ""))
pa$layers[[it]]$mapping <- aes(x = 0, y = 1.8, label = lab)
pa$layers[[it]]$aes_params$hjust <- 0; pa$layers[[it]]$aes_params$size <- 2.0
pa <- pa + scale_y_continuous(trans = e6$sq, breaks = c(0, 0.015, 0.05, 0.1, 0.25, 0.5, 1), labels = scales::percent,
                              limits = c(0, 1.8))
pb <- e6$pb
pc <- e6$pd + theme(legend.position = "right", axis.text.y = element_text(size = 5.6))
# d-f share one row, so MIC-position ticks are thinned
xs <- function(b) scale_x_continuous(breaks = b, labels = e7$pos_lab(b))
pd <- e7$pa + scale_x_continuous(breaks = c(-5, -3, -1, 0, 1, 3, 6), labels = c("≤−5", "−3", "−1", "0\nS", "+1\nR", "+3", "≥+6")) +
  leg1 + labs(x = "MIC position (dilutions\nfrom the breakpoint)")
pe <- e7$pb + xs(c(-4, -2, 0, 1, 3, 5)) + leg1 + labs(y = "LightGBM (unitigs) errors")
pf <- e7$pe + xs(c(-3, -1, 0, 1, 3, 5)) + leg1 + guides(fill = guide_legend(ncol = 1)) +
  labs(y = "Isolates by number of known\ndeterminants for the drug")
row4 <- (pd | pe | pf) + plot_layout(widths = c(1.15, 1, 1))
fig <- free(pa) / pb / pc / free(row4) + plot_layout(heights = c(1.05, 0.5, 1.0, 1.35)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc, d = pd, e = pe, f = pf), "build/main_clinical_breakpoint",
            "Fig_clinical_breakpoint", width = 180, height = 247,
            panel_sizes = list(a = c(180, 70), b = c(180, 45), c = c(180, 75), d = c(60, 70), e = c(60, 70), f = c(60, 70)))
cat("saved\n")
