# Panel source for Figs 3 and 4 (R/main_fig_representation.R, R/main_fig_markers.R); also writes tables/Fig3a_median_f1_random_vs_lineage.tsv.
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# Fig 4 (storyline C): performance on unseen strains.
# (a) median F1-macro under random CV (open) and strain-grouped CV (filled), per model x representation
# (b) schematic: strain-typical vs strain-atypical isolates
# (c) random-CV accuracy on strain-typical vs strain-atypical isolates (LightGBM)
# (d) Kover marker consistency: share of cohorts whose top rule is the same in all 5 strain-grouped folds
# (e) Kover marker identity: share of strain-grouped folds whose top rule is a known determinant of the drug (scripts/26)
# (f) which known determinants Kover selected, by representation (R/panel_determinant_bars.R)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
source("R/panel_determinant_bars.R")
rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
rep_lab1 <- c(gene_pa = "Gene P/A", gene_cn = "Gene copy no.", unitigs = "Unitigs", variants = "Short variants")
model_labels <- c(lightgbm = "LightGBM", random_forest = "Random forest", sgd_log_loss = "SGD logistic\nregression", kover = "Kover (SCM)")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")

cells <- arrow::read_parquet("data/derived/analysis_cells.parquet") |> filter(model %in% names(model_labels))
n_mech <- cells |> distinct(species, antibiotic, mechanism) |> count(mechanism)
mlab <- setNames(paste0(mech_labels[n_mech$mechanism], " resistance (n = ", n_mech$n, " cohorts)"), n_mech$mechanism)

# ---- (a) dumbbell -----------------------------------------------------------
db <- cells |> group_by(mechanism, model, representation, cv_strategy) |>
  summarise(f1 = median(f1_macro), .groups = "drop") |>
  pivot_wider(names_from = cv_strategy, values_from = f1) |>
  left_join(read.delim("tables/C_matched_gaps.tsv") |> group_by(mechanism, model, representation) |>
              summarise(drop = median(gap, na.rm = TRUE), .groups = "drop"), by = c("mechanism", "model", "representation")) |>
  mutate(
         representation = factor(representation, rev(rep_order)),
         model = factor(model, names(model_labels)), mechanism = factor(mechanism, names(mech_labels)))
write.table(db, "tables/Fig3a_median_f1_random_vs_lineage.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
pa <- ggplot(db, aes(y = representation)) +
  geom_segment(aes(x = lineage_aware, xend = random, yend = representation), colour = "grey60", linewidth = 0.6) +
  geom_point(aes(x = random), shape = 21, fill = "white", colour = "grey20", size = 2) +
  geom_point(aes(x = lineage_aware, fill = mechanism), shape = 21, colour = "grey10", size = 2.2) +
  geom_text(aes(x = 0.36, label = sprintf("−%.2f", drop)), hjust = 0, size = 2.2, colour = "grey25") +
  facet_grid(model ~ mechanism, labeller = labeller(model = model_labels, mechanism = mlab), switch = "y") +
  scale_y_discrete(labels = rep_lab1) + scale_fill_manual(values = pal_mech, guide = "none") +
  scale_x_continuous(limits = c(0.35, 1), breaks = seq(0.5, 1, 0.1)) +
  labs(x = "Median F1-macro across cohorts", y = NULL,
       subtitle = "Open circle = random CV (related isolates can be in training)\nFilled circle = strain-grouped CV (whole strains held out); number = median per-cohort drop") +
  theme_cabbage() + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold"),
                          panel.spacing.y = unit(3, "mm"))

# ---- (b) schematic ----------------------------------------------------------
sch <- bind_rows(
  tibble(lineage = "Strain 1\n(mostly resistant)", x = 1:8, R = c(1, 1, 1, 0, 1, 1, 1, 1)),
  tibble(lineage = "Strain 2\n(mostly susceptible)", x = 1:8, R = c(0, 0, 0, 0, 0, 1, 0, 0))) |>
  mutate(guess = ifelse(grepl("mostly resistant", lineage), 1, 0), atypical = R != guess,
         lineage = factor(lineage, rev(unique(lineage))))
pb <- ggplot(sch, aes(x, lineage)) +
  geom_point(data = filter(sch, atypical), shape = 21, size = 6.2, stroke = 0.9, colour = col_lineage, fill = NA) +
  geom_point(aes(fill = factor(R)), shape = 21, size = 3.6, colour = "grey10", stroke = 0.5) +
  scale_fill_manual(values = c(`1` = "grey15", `0` = "white"), labels = c(`1` = "Resistant", `0` = "Susceptible"), name = NULL) +
  scale_x_continuous(limits = c(0.4, 8.6)) + coord_cartesian(ylim = c(0.5, 2.5), clip = "off") +
  labs(x = NULL, y = NULL, subtitle = "Strain-typical vs strain-atypical isolates") +
  theme_cabbage() + theme(panel.grid = element_blank(), axis.text.x = element_blank(), legend.position = "right",
                          axis.text.y = element_text(size = 7, lineheight = 0.9))

# ---- (c) typical vs atypical accuracy -------------------------------------
dd <- read.delim("tables/C_discordant_accuracy.tsv") |> filter(model == "lightgbm") |>
  group_by(mechanism, representation) |>
  summarise(Typical = median(acc_concordant), Atypical = median(acc_discordant), .groups = "drop") |>
  pivot_longer(c(Typical, Atypical), names_to = "type", values_to = "acc") |>
  mutate(type = factor(type, c("Typical", "Atypical"), labels = c("Typical", "Atypical")),
         representation = factor(representation, rep_order), mechanism = factor(mechanism, names(mech_labels)))
MATCH_C <- list(acquired = c("gene_pa", "gene_cn", "unitigs"), mutational = c("variants", "unitigs"), mixed = "unitigs")
dd <- dd |> mutate(fk = paste(mechanism, mapply(function(r, m) r %in% MATCH_C[[m]], as.character(representation), as.character(mechanism)), sep = "."))
pc <- ggplot(dd, aes(type, acc, group = representation)) +
  geom_line(aes(colour = mechanism), linewidth = 0.6) +
  geom_point(aes(shape = representation, colour = mechanism, fill = fk), size = 2.2, stroke = 0.8) +
  facet_wrap(~mechanism, labeller = as_labeller(setNames(mech_labels, names(mech_labels)))) +
  scale_colour_manual(values = pal_mech, guide = "none") +
  scale_shape_manual(values = c(gene_pa = 21, gene_cn = 22, unitigs = 24, variants = 23), labels = rep_lab1, name = NULL) +
  scale_fill_manual(values = c(acquired.TRUE = pal_mech[["acquired"]], mixed.TRUE = pal_mech[["mixed"]], mutational.TRUE = pal_mech[["mutational"]],
                               acquired.FALSE = "white", mixed.FALSE = "white", mutational.FALSE = "white"),
                    breaks = c("acquired.TRUE", "acquired.FALSE"), name = NULL,
                    labels = c("Representation matches\nthe resistance mechanism", "Does not match")) +
  scale_x_discrete(expand = expansion(add = c(0.35, 0.35))) +
  scale_y_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.1)) +
  labs(x = NULL, y = "Accuracy, LightGBM, random CV\n(median across cohorts)") +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

# ---- (d) marker consistency across strain-grouped folds (Kover) ----------------
# Each strain-grouped training fold leaves out different lineages; does Kover pick the same top rule in all 5 folds?
MATCH <- list(acquired = c("gene_pa", "gene_cn", "unitigs"), mutational = c("variants", "unitigs"), mixed = "unitigs")
ms <- read.delim("tables/C_kover_marker_stability.tsv") |> filter(model == "kover", n_folds == 5) |>
  mutate(match = mapply(function(r, m) r %in% MATCH[[m]], rep, mechanism)) |>
  group_by(cv, mechanism, rep, match) |> summarise(share = mean(n_same == 5), n = n(), .groups = "drop") |>
  mutate(rep = factor(rep, rep_order), mechanism = factor(mechanism, names(mech_labels)))
ms_l <- filter(ms, cv == "lineage_aware") |> mutate(fk = paste(mechanism, match, sep = "."))
fill_vals <- c(setNames(unname(pal_mech[names(mech_labels)]), paste0(names(mech_labels), ".TRUE")),
               setNames(rep("white", 3), paste0(names(mech_labels), ".FALSE")))
dodge_d <- position_dodge(width = 0.75)
pd <- ggplot(ms_l, aes(mechanism, share, group = rep)) +
  geom_point(aes(shape = rep, colour = mechanism, fill = fk), size = 2.8, stroke = 0.9, position = dodge_d) +
  scale_shape_manual(values = c(gene_pa = 21, gene_cn = 22, unitigs = 24, variants = 23), labels = rep_lab1, name = NULL) +
  scale_colour_manual(values = pal_mech, guide = "none") +
  scale_fill_manual(values = fill_vals, breaks = c("acquired.TRUE", "acquired.FALSE"), name = NULL,
                    labels = c("Representation matches\nthe resistance mechanism", "Does not match")) +
  scale_x_discrete(labels = mech_labels) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  guides(fill = guide_legend(order = 1, ncol = 1, override.aes = list(shape = 21, fill = c("grey35", "white"), colour = "grey25", size = 2.4)),
         shape = guide_legend(order = 2, nrow = 2, override.aes = list(colour = "grey25", fill = "white", size = 2.2))) +
  labs(x = NULL,
       y = "Cohorts with the same top Kover\nmarker in all five strain-grouped folds") +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
                          axis.title.x = element_text(size = 6.3, colour = "grey15", margin = margin(t = 4)),
                          legend.position = "bottom", legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0.5, "mm"),
                          legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))

# ---- (e) is the selected marker a known determinant? (Kover, strain-grouped folds) ----------------------------
kn <- read.delim("tables/C_kover_marker_known.tsv") |> filter(cv == "lineage_aware", !is.na(top), top != "") |>
  mutate(match = as.character(match) %in% c("True", "TRUE")) |>
  group_by(mechanism, rep, match) |> summarise(share = mean(category == "known determinant"), n = n(), .groups = "drop") |>
  mutate(rep = factor(rep, rep_order), mechanism = factor(mechanism, names(mech_labels)), fk = paste(mechanism, match, sep = "."))
pe <- ggplot(kn, aes(mechanism, share, group = rep)) +
  geom_point(aes(shape = rep, colour = mechanism, fill = fk), size = 2.8, stroke = 0.9, position = dodge_d) +
  scale_shape_manual(values = c(gene_pa = 21, gene_cn = 22, unitigs = 24, variants = 23), labels = rep_lab1, name = NULL) +
  scale_colour_manual(values = pal_mech, guide = "none") +
  scale_fill_manual(values = fill_vals, breaks = c("acquired.TRUE", "acquired.FALSE"), name = NULL,
                    labels = c("Representation matches\nthe resistance mechanism", "Does not match")) +
  scale_x_discrete(labels = mech_labels) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "Strain-grouped folds whose top Kover\nmarker is a known determinant") +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

pe <- pe + guides(fill = guide_legend(order = 1, ncol = 1, override.aes = list(shape = 21, fill = c("grey35", "white"), colour = "grey25", size = 2.4)),
                  shape = guide_legend(order = 2, nrow = 2, override.aes = list(colour = "grey25", fill = "white", size = 2.2))) +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
row3 <- pc + (pd + theme(legend.position = "none")) + (pe + theme(legend.position = "none")) + guide_area() +
  plot_layout(design = "ABC\nDDD", widths = c(1.5, 1, 1), heights = c(1, 0.13), guides = "collect") &
  guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 21, fill = c("grey35", "white"), colour = "grey25", size = 2.4)),
         shape = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "grey25", fill = "white", size = 2.2)))
row3 <- row3 & theme(legend.box = "horizontal", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6))
# ---- (f) determinants selected, by representation -------------------------------------------------------------
pf <- make_det_bars(min_n = 3, vertical = TRUE)
