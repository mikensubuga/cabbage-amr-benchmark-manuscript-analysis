# Supplementary Fig. 6: does training only on isolates with a clear MIC give a better model?
# PRIMARY (2026-10-19): LightGBM with UNITIGS (reference configuration), random CV, server run (scripts/38_borderline_unitigs.py;
# tables/BU_by_cohort.tsv); cohorts with >= 20 resistant and susceptible clear-MIC isolates in every training fold.
# Six species; E. coli (tier 3) pending. The gene copy-number pilot (pilot/borderline_training/) is a sensitivity analysis
# reported in Supplementary Note 6.
#   A = trained on all isolates (benchmark model); C = trained on clear-MIC isolates only;
#   D = trained on a random set of isolates with an MIC, same size and resistant/susceptible counts as C.
# (a) clear-MIC test isolates: paired per-cohort differences in F1-macro
# (b) borderline test isolates: share misclassified per model
# (c) test isolates without an MIC: F1-macro per model
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
pal3 <- c("A: all isolates" = "grey35", "C: clear MIC only" = col_lgbm, "D: random,\nsame size as C" = "grey70")
s <- read.delim("tables/BU_by_cohort.tsv") |> filter(cv == "random", C_R >= 20, C_S >= 20) |>
  mutate(arm = factor(recode(model, A = names(pal3)[1], C = names(pal3)[2], D = names(pal3)[3]), names(pal3)))
n_coh <- n_distinct(paste(s$species, s$antibiotic))

# (a) ------------------------------------------------------------------------
w <- s |> filter(group == "clear") |> select(species, antibiotic, model, f1_macro) |> pivot_wider(names_from = model, values_from = f1_macro)
dd <- bind_rows(tibble(cmp = "C − D\nremoving borderline labels,\nsame training size", d = w$C - w$D),
                tibble(cmp = "C − A\ntraining on clear-MIC\nisolates only", d = w$C - w$A),
                tibble(cmp = "D − A\nsmaller training set\nalone", d = w$D - w$A)) |>
  group_by(cmp) |> mutate(cmp = paste0(cmp, sprintf("\nmedian %+.3f", median(d)))) |> ungroup() |>
  mutate(cmp = factor(cmp, rev(unique(cmp))))
med <- dd |> group_by(cmp) |> summarise(m = median(d), .groups = "drop")
XL <- 0.12   # display range; cohorts beyond it are drawn at the edge as arrowheads (statistics use all cohorts)
dd <- dd |> mutate(out = abs(d) > XL, dx = pmax(pmin(d, XL), -XL))
pa <- ggplot(dd, aes(dx, cmp)) +
  annotate("rect", xmin = -0.02, xmax = 0.02, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_point(data = filter(dd, !out), position = position_jitter(height = 0.18, width = 0, seed = 1), size = 0.9, alpha = 0.45, colour = "grey30") +
  geom_point(data = filter(dd, out), aes(shape = ifelse(d > 0, "r", "l")), size = 1.6, colour = "grey20",
             position = position_jitter(height = 0.18, width = 0, seed = 1), show.legend = FALSE) +
  scale_shape_manual(values = c(r = "\u25B6", l = "\u25C0")) +
  geom_point(data = med, aes(m, cmp), shape = 23, size = 2.8, fill = col_lgbm, colour = "grey10", stroke = 0.4) +
  scale_x_continuous(limits = c(-XL, XL), breaks = seq(-0.1, 0.1, 0.05)) +
  labs(x = "Difference in F1-macro on clear-MIC test isolates", y = NULL,
       subtitle = sprintf("Clear-MIC test isolates (one point per cohort; n = %d; shaded = ±0.02)", n_coh)) +
  theme_cabbage() + theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), axis.text.y = element_text(size = 6.5, lineheight = 0.9))

# (b), (c) --------------------------------------------------------------------
lvl <- function(grp, var, lab, sub, pct) {
  x <- s |> filter(group == grp) |> mutate(v = .data[[var]]) |> filter(!is.na(v))   # cohorts with no isolates in the group are undefined
  m <- x |> group_by(arm) |> summarise(v = median(v, na.rm = TRUE), .groups = "drop")
  ggplot(x, aes(arm, v)) +
    geom_line(aes(group = paste(species, antibiotic)), colour = "grey85", linewidth = 0.25) +
    geom_point(aes(colour = arm), size = 0.8, alpha = 0.5) +
    geom_crossbar(data = m, aes(ymin = v, ymax = v, colour = arm), width = 0.55, linewidth = 0.5) +
    geom_text(data = m, aes(label = if (pct) scales::percent(v, accuracy = 0.1) else sprintf("%.3f", v)),
              vjust = -0.9, hjust = -0.15, size = 2.3, colour = "grey10", fontface = "bold") +
    scale_colour_manual(values = pal3, guide = "none") +
    scale_x_discrete(labels = function(z) sub("^([ACD]): ", "\\1\n", z)) +
    scale_y_continuous(labels = if (pct) scales::percent else waiver()) +
    labs(x = NULL, y = lab, subtitle = sub) +
    theme_cabbage() + theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3), axis.text.x = element_text(size = 6.2, lineheight = 0.9))
}
pb <- lvl("borderline", "error", "Misclassified", "Borderline test isolates\n(highest S or lowest R dilution)", TRUE)
pc <- lvl("no_mic", "f1_macro", "F1-macro", "Test isolates without an MIC", FALSE)

fig <- pa / (pb | pc) + plot_layout(heights = c(0.9, 1)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc), "build/supp/figS_borderline_training", "FigS_borderline_training",
            width = 180, height = 170, panel_sizes = list(a = c(180, 75), b = c(90, 85), c = c(90, 85)))
cat("saved\n")
