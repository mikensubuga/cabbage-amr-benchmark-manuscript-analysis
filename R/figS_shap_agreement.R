# Supplementary Fig 6 (consolidated 2026-10-22): LightGBM SHAP and Kover, the parts not shown in main Fig 4.
# (a) rank of Kover's most frequent top rule among LightGBM's SHAP-ordered features   <- R/panels_shap.R pb
# (b, c) SHAP beeswarms for N. gonorrhoeae ciprofloxacin (short variants) and S. pneumoniae penicillin (unitigs)
# Cohort names are facet strips because save_figure() strips subtitles.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R"); source("R/_panels.R")
es <- get_panels("R/panels_shap.R")
bee_strip <- function(p, lab) { p$data$ttl <- lab
  p + facet_wrap(~ttl, labeller = label_parsed) + theme(strip.text = element_text(size = 6.5, face = "plain")) }
pb <- bee_strip(es$pe, "italic('N. gonorrhoeae')~ciprofloxacin~(short~variants)")
pc <- bee_strip(es$pf, "italic('S. pneumoniae')~penicillin~(unitigs)")
fig <- free(es$pb) / ((pb | pc) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) +
  plot_layout(heights = c(0.45, 1.3)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = es$pb, b = pb, c = pc), "build/supp/figS_shap_agreement", "FigS_shap_agreement",
            width = 180, height = 170, panel_sizes = list(a = c(180, 45), b = c(90, 90), c = c(90, 90)))
cat("saved\n")
