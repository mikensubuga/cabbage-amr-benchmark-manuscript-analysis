# Panel source for Fig. 3 (R/main_fig_representation.R); also writes tables/Fig2a_median_f1_by_rep.tsv and tables/Fig3c_training_time.tsv.
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# Fig 3 (A1): which representation each genetic basis of resistance needs, and what it costs. LightGBM (pre-specified).
# (a) F1-macro per cohort for each representation, by genetic basis (columns) and CV scheme (rows, labelled on the left);
#     dots coloured by species; grey point + bar = median and 95% bootstrap CI
# (b) within-cohort F1-macro difference from unitigs for the other three representations; dots = cohorts under
#     strain-grouped CV (coloured by species); filled point + bar = median and 95% bootstrap CI (tables/A1_group_tests.tsv),
#     open point = median under random CV; grey band = +-0.02 equivalence margin
# (c) training time per fold; dot = cohort (median over folds, both CV schemes); tick = median across cohorts;
#     label = median and its multiple of the gene copy number median
# The species-level comparison previously shown as 3b is now R/figS_representation_by_species.R.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(ggbeeswarm); library(patchwork)})
source("R/theme_cabbage.R")
set.seed(20260928)
DELTA <- 0.02
rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
rep_labels <- c(gene_pa = "Gene\nP/A", gene_cn = "Gene\ncopy no.", unitigs = "Unitigs", variants = "Short\nvariants")
rep_lab1 <- c(gene_pa = "Gene P/A", gene_cn = "Gene copy no.", unitigs = "Unitigs", variants = "Short variants")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")

cells <- read_parquet("data/derived/analysis_cells.parquet") |> filter(model == "lightgbm") |>
  mutate(representation = factor(representation, rep_order), mechanism = factor(mechanism, names(mech_labels)),
         cv_strategy = factor(cv_strategy, names(cv_labels)), species = factor(species, sp_order))
n_mech <- cells |> distinct(species, antibiotic, mechanism) |> count(mechanism)
mech_lab_n <- setNames(paste0(mech_labels[as.character(n_mech$mechanism)], " (n = ", n_mech$n, ")"), n_mech$mechanism)
boot_med <- function(x, B = 2000) quantile(replicate(B, median(sample(x, replace = TRUE))), c(.025, .975))
summ <- cells |> group_by(cv_strategy, mechanism, representation) |>
  summarise(med = median(f1_macro), lo = boot_med(f1_macro)[1], hi = boot_med(f1_macro)[2], .groups = "drop")
write.table(summ, "tables/Fig2a_median_f1_by_rep.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

sp_scale <- scale_colour_manual(values = pal_species, labels = species_labels, name = NULL, drop = FALSE,
                                guide = guide_legend(nrow = 1, override.aes = list(size = 2.2, alpha = 1)))

# ---- (a) F1-macro per cohort and representation, CV scheme labelled on the left ------------------------------------------------------
pa <- ggplot(cells, aes(representation, f1_macro)) +
  geom_quasirandom(aes(colour = species), width = 0.32, size = 0.95, alpha = 0.9, stroke = 0) +
  geom_linerange(data = summ, aes(y = med, ymin = lo, ymax = hi), colour = "grey35", linewidth = 0.45) +
  geom_point(data = summ, aes(y = med), shape = 21, fill = "grey35", colour = "white", stroke = 0.3, size = 1.5) +
  geom_text(data = summ, aes(y = med, label = sprintf("%.2f", med)), nudge_x = 0.42, size = 2.2, colour = "grey30") +
  facet_grid(cv_strategy ~ mechanism, switch = "y", labeller = labeller(cv_strategy = cv_labels, mechanism = mech_lab_n)) +
  scale_x_discrete(labels = rep_labels) + sp_scale +
  coord_cartesian(ylim = c(0.4, 1)) +
  labs(x = NULL, y = "F1-macro (LightGBM)") +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), legend.position = "bottom",
                          legend.text = element_text(face = "italic"), strip.placement = "outside",
                          strip.text.y.left = element_text(angle = 90, face = "bold", hjust = 0.5),
                          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

# ---- (b) within-cohort difference from unitigs ---------------------------------------------------------------
oth <- c("gene_pa", "gene_cn", "variants")
W <- cells |> select(species, antibiotic, mechanism, cv_strategy, representation, f1_macro) |>
  pivot_wider(names_from = representation, values_from = f1_macro) |>
  pivot_longer(all_of(oth), names_to = "rep", values_to = "f1") |>
  mutate(d = f1 - unitigs, rep = factor(rep, rev(oth)))
G <- read.delim("tables/A1_group_tests.tsv") |>
  filter(layer == "pooled", model_sel == "lightgbm") |>
  transmute(cv_strategy = factor(cv_strategy, names(cv_labels)), mechanism = factor(mechanism, names(mech_labels)),
            rep = factor(sub("unitigs - ", "", comparison), rev(oth)), m = -median, lo = -ci_hi, hi = -ci_lo)
la <- filter(W, cv_strategy == "lineage_aware")
pb <- ggplot(la, aes(d, rep)) +
  annotate("rect", xmin = -DELTA, xmax = DELTA, ymin = -Inf, ymax = Inf, fill = "grey88") +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_quasirandom(aes(colour = species), orientation = "y", width = 0.3, size = 0.9, alpha = 0.85, stroke = 0) +
  geom_linerange(data = filter(G, cv_strategy == "lineage_aware"), aes(x = m, xmin = lo, xmax = hi, y = rep),
                 inherit.aes = FALSE, colour = "grey10", linewidth = 0.6) +
  geom_point(data = filter(G, cv_strategy == "lineage_aware"), aes(m, rep), shape = 21, fill = "grey10", colour = "white",
             stroke = 0.3, size = 1.9) +
  geom_point(data = filter(G, cv_strategy == "random"), aes(m, rep), shape = 21, fill = "white", colour = "grey10",
             stroke = 0.6, size = 1.9, position = position_nudge(y = 0.32)) +
  facet_wrap(~mechanism, labeller = as_labeller(mech_lab_n)) +
  scale_y_discrete(labels = rep_lab1) + sp_scale +
  scale_x_continuous(breaks = seq(-0.4, 0.2, 0.2)) +
  coord_cartesian(xlim = c(-0.55, 0.3)) +
  labs(x = "F1-macro difference from unitigs within each cohort (< 0: worse than unitigs)", y = NULL) +
  theme_cabbage() + theme(legend.position = "none", panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
key_b <- ggplot() + theme_void() +
  annotate("point", x = 0, y = 0, shape = 21, fill = "grey10", colour = "white", size = 1.9) +
  annotate("text", x = 0.06, y = 0, label = "Median, 95% CI (strain-grouped CV)", hjust = 0, size = 2.1) +
  annotate("point", x = 1.1, y = 0, shape = 21, fill = "white", colour = "grey10", stroke = 0.6, size = 1.9) +
  annotate("text", x = 1.16, y = 0, label = "Median (random CV)", hjust = 0, size = 2.1) +
  annotate("rect", xmin = 1.9, xmax = 1.98, ymin = -0.4, ymax = 0.4, fill = "grey88") +
  annotate("text", x = 2.03, y = 0, label = "±0.02 equivalence margin", hjust = 0, size = 2.1) +
  coord_cartesian(xlim = c(-0.05, 2.7), ylim = c(-1, 1))

# ---- (c) training cost per representation ------------------------------------------
# dot = one cohort (median LightGBM training time per fold, both CV schemes), coloured by species as in a and b;
# black tick = median across cohorts; label = median and multiple of gene copy number
fold_t <- read_parquet("data/derived/analysis_folds.parquet") |> filter(model == "lightgbm", representation %in% rep_order)
TT <- fold_t |> group_by(species, antibiotic, representation) |> summarise(t = median(train_time_s), .groups = "drop") |>
  mutate(species = factor(species, sp_order))
cost_order <- c("gene_pa", "gene_cn", "variants", "unitigs")            # top to bottom, same order as b; cost rises downwards
TT <- TT |> mutate(representation = factor(representation, rev(cost_order)))
fmt_t <- function(x) ifelse(x < 60, sprintf("%.1f s", x), ifelse(x < 3600, sprintf("%.0f s", x), sprintf("%.1f h", x / 3600)))
med_t <- TT |> group_by(representation) |> summarise(m = median(t), hi = max(t), .groups = "drop")
ref <- med_t$m[med_t$representation == "gene_cn"]
med_t <- med_t |> mutate(lab = ifelse(representation == "gene_cn", paste0(fmt_t(m), " (reference)"),
                                      paste0(fmt_t(m), " (", formatC(signif(m / ref, 2), format = "fg", big.mark = ","), "×)")))
pc <- ggplot(TT, aes(t, representation)) +
  geom_quasirandom(aes(colour = species), orientation = "y", width = 0.28, size = 0.8, alpha = 0.85, stroke = 0) +
  geom_point(data = med_t, aes(m, representation), shape = "|", size = 5, colour = "grey10") +
  geom_text(data = med_t, aes(x = 3e5, y = representation, label = lab), hjust = 0, size = 2.2, colour = "grey20") +
  scale_x_log10(breaks = c(1, 10, 60, 600, 3600, 36000, 86400), labels = c("1 s", "10 s", "1 min", "10 min", "1 h", "10 h", "1 day"),
                expand = expansion(mult = c(0.02, 0))) +
  scale_y_discrete(labels = rep_lab1) + sp_scale +
  coord_cartesian(xlim = c(0.15, 2.6e7), clip = "off") +
  labs(x = "Training time per fold (LightGBM, log scale)", y = NULL) +
  theme_cabbage() + theme(legend.position = "none", panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
# the label column sits to the right of 1 day: hide gridlines there by drawing a white box
pc <- pc + annotate("rect", xmin = 2e5, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "white")
pc$layers <- c(pc$layers[length(pc$layers)], pc$layers[-length(pc$layers)])

write.table(med_t, "tables/Fig3c_training_time.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(med_t)
