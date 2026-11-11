# Supplementary Fig: details behind Fig 7 (random CV).
# (a) share of isolates within one dilution of the breakpoint among isolates misclassified by all 16 ML configurations
#     and among all other isolates, by species (formerly Fig 7b)
# (b) LightGBM predicted probability of resistance by MIC position within each label (formerly breakpoint-robustness c)
# (c) share of isolates with a ResFinder resistance call for the cohort's drug by MIC position, M. tuberculosis and the other six
#     species (cohorts in which ResFinder calls resistance). ResFinder's cached output does not list PointFinder mutations, so
#     calls are used rather than determinant counts; this adds M. tuberculosis, which AMRFinderPlus (Fig 7e) cannot cover.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")
pos_lab <- function(k) ifelse(k == 0, "0\nS", ifelse(k == 1, "+1\nR", ifelse(k > 0, paste0("+", k), as.character(k))))
band <- annotate("rect", xmin = -0.5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey92")
xk <- scale_x_continuous(breaks = -4:5, labels = function(b) pos_lab(b))

f <- read_parquet("data/derived/isolate_error_floor.parquet") |> filter(!is.na(k))
b <- f |> group_by(species, consensus_error) |> summarise(share = mean(near_bp), n = n(), .groups = "drop") |>
  bind_rows(f |> group_by(consensus_error) |> summarise(share = mean(near_bp), n = n()) |> mutate(species = "All species")) |>
  mutate(grp = ifelse(consensus_error, "Isolates misclassified by every one of the\n16 ML configurations", "All other isolates (classified correctly by at\nleast one configuration)"),
         sp = factor(species, rev(c(sp_order, "All species"))))
pa <- ggplot(b, aes(share, sp)) +
  geom_line(aes(group = sp), colour = "grey75", linewidth = 0.5) +
  geom_point(aes(shape = grp, fill = grp), size = 2.2, colour = "grey15") +
  scale_shape_manual(values = c(21, 21), name = NULL) +
  scale_fill_manual(values = setNames(c("grey15", "white"), c("Isolates misclassified by every one of the\n16 ML configurations", "All other isolates (classified correctly by at\nleast one configuration)")), name = NULL) +
  guides(shape = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
  scale_y_discrete(labels = c(species_labels, "All species" = "All species")) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.7)) +
  labs(x = "Isolates whose MIC is within one\ndilution of the breakpoint", y = NULL,
       subtitle = "Are persistently misclassified isolates\nmore often borderline?") +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom", legend.direction = "vertical")


# (c) predicted probability of resistance tracks MIC within each label

p <- read.delim("data/precomputed/F_robust_prob_by_k.tsv") |> filter(n >= 200) |> mutate(lab = ifelse(y_true == 1, "Labelled resistant", "Labelled susceptible"))
pb <- ggplot(p, aes(k, mean, colour = lab)) + band +
  geom_linerange(aes(ymin = q25, ymax = q75), linewidth = 0.4, alpha = 0.6) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  scale_colour_manual(values = c("Labelled resistant" = "grey15", "Labelled susceptible" = "grey60"), name = NULL) + xk +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "MIC position", y = "LightGBM predicted P(resistant)",
       subtitle = "Predicted P(resistant)\ntracks MIC within each label") +
  theme_cabbage() + theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))


# (c) ResFinder resistance call by MIC position
covd <- read.delim("tables/B_ml_vs_resfinder_by_cohort.tsv") |> filter(coverage_class == "covered") |> distinct(species, antibiotic)
rf <- read_parquet("data/derived/isolate_error_floor.parquet", col_select = c("species", "antibiotic", "y_true", "k", "resfinder_error")) |>
  filter(!is.na(k)) |> inner_join(covd, by = c("species", "antibiotic")) |>
  mutate(rf_R = ifelse(resfinder_error == 1, 1 - y_true, y_true), k = pmin(pmax(k, -3), 5),
         set = ifelse(species == "Mycobacterium_tuberculosis", "M. tuberculosis", "Other six species")) |>
  group_by(set, k) |> summarise(share = mean(rf_R), n = n(), .groups = "drop") |> filter(n >= 100) |>
  mutate(set = factor(set, c("M. tuberculosis", "Other six species")))
write.table(rf, "tables/F_resfinder_call_by_k.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
pc <- ggplot(rf, aes(k, share, fill = set)) + band +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(data = function(x) filter(x, set == "M. tuberculosis"), aes(label = scales::percent(share, accuracy = 1)),
            position = position_dodge(width = 0.8), vjust = -0.4, hjust = 0.9, size = 1.9, colour = "grey20") +
  scale_fill_manual(values = c("M. tuberculosis" = pal_species[["Mycobacterium_tuberculosis"]], "Other six species" = col_catalogue),
                    name = NULL, labels = c(expression(italic("M. tuberculosis")), "Other six species")) +
  scale_x_continuous(breaks = -3:5, labels = function(b) pos_lab(b)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.05), expand = expansion(mult = c(0, 0))) +
  labs(x = "MIC position", y = "Isolates with a ResFinder\nresistance call for the drug") +
  theme_cabbage() + theme(legend.position = "bottom", legend.key.size = unit(3, "mm"),
                          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3), panel.grid.major.x = element_blank())

fig <- (pa | pb) / (pc + plot_spacer() + plot_layout(widths = c(1.3, 0.7))) + plot_layout(heights = c(1, 0.9)) +
  plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc), "build/supp/figS_breakpoint_extra", "FigS_breakpoint_extra", width = 180, height = 175,
            panel_sizes = list(a = c(90, 95), b = c(90, 95), c = c(110, 80)))
cat("saved\n")
