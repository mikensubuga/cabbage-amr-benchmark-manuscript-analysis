# Supplementary Fig: composition of the benchmark data (reviewer comments DR6/DR7).
# (a) resistance labels per species by source (available in PATRIC/BV-BRC vs only in further CABBAGE sources)
# (b) cohorts per species by data tier (the panel previously shown as Fig 2a): a cohort is "PATRIC baseline" if PATRIC
#     alone held at least 500 records for it, and "CABBAGE-enriched" otherwise. The tier describes whether PATRIC could
#     have supported the cohort, not where its labels came from; in 45 of the 126 PATRIC-baseline cohorts the majority
#     of labels still came only from CABBAGE sources (see tables/R1_label_sources_by_cohort.tsv).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")

d <- read.delim("tables/R1_label_sources_by_species.tsv") |>
  transmute(sp = factor(sp, rev(sp_order)), `Available in PATRIC (BV-BRC)` = patric,
            `Only from further CABBAGE sources` = cabbage_only, n = traced) |>
  pivot_longer(c(`Available in PATRIC (BV-BRC)`, `Only from further CABBAGE sources`), names_to = "source", values_to = "labels") |>
  mutate(source = factor(source, c("Available in PATRIC (BV-BRC)", "Only from further CABBAGE sources")))
tot <- distinct(d, sp, n)
pa <- ggplot(d, aes(labels, sp, fill = source)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(data = tot, aes(n, sp, label = scales::comma(n)), inherit.aes = FALSE, hjust = -0.12, size = 2.1, colour = "grey25") +
  scale_fill_manual(values = c("Available in PATRIC (BV-BRC)" = col_neutral_light,
                               "Only from further CABBAGE sources" = col_neutral_dark), name = NULL) +
  scale_y_discrete(labels = species_labels) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Resistant/susceptible labels traced to source records", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
                          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

tier <- read.delim("data/precomputed/R1_cohorts.tsv") |> count(species, tier) |>
  mutate(sp = factor(species, rev(sp_order)),
         tier = factor(tier, c("patric_baseline", "cabbage_enriched"), c("PATRIC baseline", "CABBAGE-enriched")))
ntot <- tier |> group_by(sp) |> summarise(n = sum(n), .groups = "drop")
pb <- ggplot(tier, aes(n, sp, fill = tier)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  geom_text(data = ntot, aes(n, sp, label = n), inherit.aes = FALSE, hjust = -0.3, size = 2.1, colour = "grey25") +
  scale_fill_manual(values = c("PATRIC baseline" = col_neutral_light, "CABBAGE-enriched" = col_neutral_dark), name = NULL) +
  scale_y_discrete(labels = species_labels) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12)), breaks = c(0, 20, 40)) +
  labs(x = "Species–antibiotic cohorts", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom",
                          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

fig <- pa / pb + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "a")
dir.create("build/supp/figS_label_sources", recursive = TRUE, showWarnings = FALSE)
save_figure(fig, list(a = pa, b = pb), "build/supp/figS_label_sources", "FigS_label_sources", width = 120, height = 140)
cat("saved\n")
