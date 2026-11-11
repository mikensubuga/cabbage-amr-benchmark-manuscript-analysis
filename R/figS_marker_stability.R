# Supplementary Fig (storyline C): does the model pick the same marker when different strains are held out?
# Kover (rule count chosen by nested CV) learns 0-10 rules per fold; we take each fold's most important rule.
# Under strain-grouped CV each of the 5 folds is trained without a different set of strains. We count, per cohort,
# how many folds share the most common top rule (a fold with no rule never agrees). Run with arg "kover_bound" for
# the legacy single-rule version.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("R/theme_cabbage.R")
model_sel <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(model_sel)) model_sel <- "kover"
rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
rep_labels <- c(gene_pa = "Gene\nP/A", gene_cn = "Gene\ncopy no.", unitigs = "Unitigs", variants = "Short\nvariants")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
cats <- c("Same marker in all 5 folds", "Same marker in 4 of 5", "Same marker in 3 of 5", "Different markers in most folds (≤ 2 of 5 agree)")
pal_seq <- setNames(c("grey20", "grey45", "grey70", "grey90"), cats)   # neutral greys, dark = most stable (main-text summary is Fig 4d)

d <- read.delim("tables/C_kover_marker_stability.tsv") |>
  filter(model == model_sel, cv == "lineage_aware", n_folds == 5) |>
  mutate(cat = factor(case_when(n_same == 5 ~ cats[1], n_same == 4 ~ cats[2], n_same == 3 ~ cats[3], TRUE ~ cats[4]), cats),
         rep = factor(rep, rep_order), mechanism = factor(mechanism, names(mech_labels)))
n_mech <- d |> distinct(species, antibiotic, mechanism) |> count(mechanism)
mlab <- setNames(paste0(mech_labels[n_mech$mechanism], " resistance (n = ", n_mech$n, ")"), n_mech$mechanism)
s <- d |> count(mechanism, rep, cat) |> group_by(mechanism, rep) |> mutate(share = n / sum(n)) |> ungroup()
top <- s |> filter(cat == cats[1])

p <- ggplot(s, aes(rep, share, fill = cat)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = top, aes(y = share / 2, label = scales::percent(share, accuracy = 1)), colour = "white", size = 2.4, fontface = "bold") +
  facet_wrap(~mechanism, labeller = as_labeller(mlab)) +
  scale_fill_manual(values = pal_seq, name = NULL) +
  scale_x_discrete(labels = rep_labels) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(ncol = 2)) +
  labs(x = NULL, y = "Share of cohorts",
       title = "Does the model pick the same genomic marker when different strains are held out?",
       subtitle = paste0(if (model_sel == "kover") "Kover (set covering machine; number of rules chosen by cross-validation): most important rule per training fold.\n" else
                         "Kover with bound selection (legacy; one rule per fold): the selected rule in each training fold.\n",
                         "Under strain-grouped CV each of the 5 folds is trained without a different set of strains;\nbars show, per cohort, how often the folds agreed (a fold that selected no rule counts as disagreeing).\n",
                         "Unitigs can look less stable because one gene is split into several unitigs (different pieces of the same gene).")) +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
                          plot.title = element_text(size = 9, face = "bold"))
p <- strip_titles(p)  # journal style: description in manuscript/figure_legends.md
dir.create("build/supp/figS_marker_stability", recursive = TRUE, showWarnings = FALSE)
ggsave(sprintf("build/supp/figS_marker_stability/FigS_marker_stability%s.png", if (model_sel == "kover") "" else "_kover_bound"), p, width = 180, height = 105, units = "mm", dpi = 300, bg = "white", device = ragg::agg_png)
ggsave(sprintf("build/supp/figS_marker_stability/FigS_marker_stability%s.svg", if (model_sel == "kover") "" else "_kover_bound"), p, width = 180, height = 105, units = "mm", device = svglite::svglite)
if (model_sel == "kover") export_source_data(p, list(), "FigS_marker_stability")
cat("saved\n")
