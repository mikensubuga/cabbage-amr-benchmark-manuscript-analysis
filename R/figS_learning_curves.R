# Supplementary Fig 7: learning curves under strain-grouped CV, 12 cohorts (Fig 8b shows four of them).
# Local pilot (LightGBM with gene copy number; 4 acquired cohorts; scripts/33) + server (LightGBM with short variants;
# 8 mutational or rare-resistance cohorts; handover/outgoing/learning_curve). Only the training data are subsampled; every
# point is scored on the same held-out strains. Points = mean over folds x 3 repeats; bars = SD; one-class test folds excluded
# (scripts/36_learning_curve_summary.py). Promoted from R/review_learning_curve.R on 2026-10-20.
# (a) F1-macro curves  (b) effect of the last doubling of data (F1-macro and VME)  (c) F1-macro lost by reducing strain diversity at 25%
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
lab_cohort <- function(sp, ab, rep) paste0(species_labels[sp], " ", gsub("_", " ", ab), "\n", ifelse(rep == "gene_cn", "gene copy no.", "short variants"))
# plotmath version (italic species) for strips and axis labels
pm <- function(x) { p <- strsplit(x, "\n"); sapply(p, function(v) { w <- strsplit(v[1], " ")[[1]]
  sprintf("italic('%s %s')~'%s'", w[1], w[2], paste(w[-(1:2)], collapse = " ")) }) }  # representation given in the legend
pm_lab <- function(x) parse(text = pm(x))
r <- read.delim("tables/LC_all_results.tsv") |> filter(two_class %in% c(TRUE, "True")) |>
  mutate(cohort = lab_cohort(species, antibiotic, representation))
lv <- r |> distinct(set, species, antibiotic, cohort) |> arrange(set, species, antibiotic) |> pull(cohort)
full <- r |> filter(scheme == "full")
r2 <- bind_rows(r |> filter(scheme != "full"), full |> mutate(scheme = "isolates"), full |> mutate(scheme = "lineages"))
s <- r2 |> group_by(cohort, scheme, frac) |>
  summarise(n = mean(n_train), m = mean(f1_macro), sd = sd(f1_macro), .groups = "drop") |>
  mutate(cohort = factor(cohort, lv),
         scheme = factor(scheme, c("isolates", "lineages"), c("Strain diversity kept", "Strain diversity reduced")))
pa <- ggplot(s, aes(n, m, colour = scheme)) +
  geom_errorbar(aes(ymin = m - sd, ymax = m + sd), width = 0, linewidth = 0.3, alpha = 0.6, position = position_dodge(width = 0.08)) +
  geom_line(linewidth = 0.55, position = position_dodge(width = 0.08)) + geom_point(size = 1.1, position = position_dodge(width = 0.08)) +
  geom_point(data = filter(s, frac == 1), colour = "black", size = 1.6) +
  facet_wrap(~cohort, ncol = 4, scales = "free_x", labeller = as_labeller(function(x) pm(x), label_parsed)) +
  scale_x_log10(labels = scales::comma) + coord_cartesian(ylim = c(0.4, 1)) +
  scale_colour_manual(values = c("grey25", col_lineage_light), name = "Same number of training isolates:") +
  labs(x = "Training isolates (log scale)", y = "F1-macro on unseen strains") +
  theme_cabbage() + theme(legend.position = "top", legend.title = element_text(size = 6.2, face = "bold"), strip.text = element_text(size = 5.8, lineheight = 0.9),
                          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))

sm <- read.delim("tables/LC_summary.tsv") |> mutate(cohort = factor(lab_cohort(species, antibiotic, representation), rev(lv)))
gl <- sm |> transmute(cohort, `F1-macro gain` = f1_gain_last_doubling, `Change in very major errors (points)` = 100 * vme_change_last_doubling) |>
  pivot_longer(-cohort) |> mutate(name = factor(name, c("F1-macro gain", "Change in very major errors (points)")))
pb <- ggplot(gl, aes(value, cohort)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = value, yend = cohort), colour = "grey70", linewidth = 0.4) +
  geom_point(size = 1.8, colour = "grey20") +
  facet_wrap(~name, scales = "free_x") +
  scale_y_discrete(labels = pm_lab) +
  labs(x = "Effect of the last doubling of training data (half to all)", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(size = 5.4, lineheight = 0.85), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
pc <- ggplot(sm, aes(diversity_effect_f1_25, cohort)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = diversity_effect_f1_25, yend = cohort), colour = col_lineage_light, linewidth = 0.5) +
  geom_point(size = 1.8, colour = col_lineage_light) +
  labs(x = "F1-macro lost when strain diversity\nis reduced (25% of training data)", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_blank(), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
fig <- pa / (pb + pc + plot_layout(widths = c(2, 1))) + plot_layout(heights = c(1.5, 1)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc), "build/supp/figS_learning_curves", "FigS_learning_curves", width = 180, height = 230,
            panel_sizes = list(a = c(180, 130), b = c(120, 80), c = c(60, 80)))
cat("saved\n")
