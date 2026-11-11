# Main Fig 4 (consolidated 2026-10-22): without the mechanism models learn strain; with it, two models agree.
# (a) schematic of strain-typical and strain-atypical isolates      <- R/panels_lineage.R pb
# (b) LightGBM accuracy on typical vs atypical isolates (random CV) <- R/panels_lineage.R pc
# (c) Kover's top rule is a known determinant (strain-grouped folds) <- R/panels_lineage.R pe
# (d) the same question for LightGBM (top SHAP feature) and Kover   <- R/panels_shap.R pa
# (e, f) SHAP beeswarms, K. pneumoniae ceftazidime (gene copy number) and M. tuberculosis rifampicin (short variants)
# Moved out: old 4d (marker stability) -> Supp Fig 4; SHAP rank agreement + two beeswarms -> Supp Fig 6.
# save_figure() strips subtitles, so the beeswarm cohort names are carried as facet strips.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e4 <- get_panels("R/panels_lineage.R"); es <- get_panels("R/panels_shap.R")
small <- theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
bee_strip <- function(p, lab) { p$data$ttl <- lab
  p + facet_wrap(~ttl, labeller = label_parsed) + theme(strip.text = element_text(size = 6.5, face = "plain")) }
pa <- e4$pb + scale_y_discrete(labels = function(x) sub("\n", " ", x)) +
  theme(axis.text.y = element_text(size = 6.5), legend.text = element_text(size = 6))
pb <- e4$pc + theme(legend.position = "none", panel.spacing.x = unit(3, "mm"), axis.text.x = element_text(size = 5.6))
pc <- e4$pe + theme(legend.position = "none")
pd <- es$pa + labs(x = NULL) + guides(fill = guide_legend(ncol = 1)) +
  theme(legend.position = "top", legend.justification = "left", legend.text = element_text(size = 5.6))
leg_src <- e4$pe + guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 21, fill = c("grey35", "white"), colour = "grey25", size = 2.4)),
                          shape = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "grey25", fill = "white", size = 2.2))) +
  theme(legend.position = "bottom", legend.box = "horizontal") + small
leg <- wrap_elements(full = cowplot::get_plot_component(leg_src, "guide-box-bottom"))
pe <- bee_strip(es$pc, "italic('K. pneumoniae')~ceftazidime~(gene~copy~number)")
pf <- bee_strip(es$pd, "italic('M. tuberculosis')~rifampicin~(short~variants)")
row2 <- (pb | pc | pd) + plot_layout(widths = c(1.25, 0.95, 0.9))
bees <- (pe | pf) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig <- free(pa) / free(row2) / leg / bees + plot_layout(heights = c(0.42, 1.3, 0.1, 1.3)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", "", "e", "f")))
save_figure(fig, list(a = pa, b = pb, c = pc, d = pd, e = pe, f = pf), "build/main_markers", "Fig_markers",
            width = 180, height = 225,
            panel_sizes = list(a = c(180, 30), b = c(70, 75), c = c(55, 75), d = c(55, 75), e = c(90, 90), f = c(90, 90)))
cat("saved\n")
