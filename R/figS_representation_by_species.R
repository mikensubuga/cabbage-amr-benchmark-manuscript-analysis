# Supplementary Fig: unitigs vs gene copy number by species and genetic basis of resistance (formerly Fig 3b).
# Dot = one cohort, coloured by genetic basis; black bar = median per species x basis; grey band = +-0.02 equivalence margin.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(ggplot2); library(ggbeeswarm); library(patchwork)})
source("R/theme_cabbage.R")
set.seed(20260928)
DELTA <- 0.02
rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
rep_labels <- c(gene_pa = "Gene\nP/A", gene_cn = "Gene\ncopy no.", unitigs = "Unitigs", variants = "Short\nvariants")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")

D <- read.delim("tables/A1_cohort_deltas.tsv") |>
  filter(model_sel == "lightgbm", comparison == "unitigs - gene_cn") |>
  mutate(species = factor(species, rev(sp_order)), cv_strategy = factor(cv_strategy, names(cv_labels)),
         mechanism = factor(mechanism, names(mech_labels)))
med <- D |> group_by(cv_strategy, species, mechanism) |> summarise(m = median(D), .groups = "drop")
pb <- ggplot(D, aes(D, species, colour = mechanism)) +
  annotate("rect", xmin = -DELTA, xmax = DELTA, ymin = -Inf, ymax = Inf, fill = "grey88") +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_quasirandom(aes(group = mechanism), orientation = "y", size = 1.1, alpha = 0.8, width = 0.28, dodge.width = 0.7) +
  geom_point(data = med, aes(m, species, group = mechanism), shape = "|", size = 4, colour = "grey10",
             position = position_dodge(width = 0.7)) +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_y_discrete(labels = species_labels) +
  scale_colour_manual(values = pal_mech, labels = mech_labels, name = NULL) +
  labs(x = "Δ F1-macro, unitigs − gene copy number  (> 0: unitigs better)", y = NULL,
       subtitle = "Dot = one cohort, coloured by mechanism; black bar = median of that species × mechanism\nGrey band = ±0.02 F1-macro equivalence margin") +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"))

pb <- pb + theme(legend.position = "bottom")
save_figure(pb, list(), "build/supp/figS_representation_by_species", "FigS_representation_by_species", width = 180, height = 100)
cat("saved\n")
