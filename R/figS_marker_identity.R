# Supplementary Fig: what Kover's top marker is, per strain-grouped fold (scripts/26_C_kover_marker_identity.py).
# Bars: share of folds whose top-ranked rule is a known determinant of the drug, an AMR gene of another class,
# another gene or locus, or sequence that could not be placed (unitigs outside known AMR genes and the reference).
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("R/theme_cabbage.R")
rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
rep_labels <- c(gene_pa = "Gene\nP/A", gene_cn = "Gene\ncopy no.", unitigs = "Unitigs", variants = "Short\nvariants")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
cats <- c("known determinant" = "Known determinant of the drug", "AMR gene, other drug class" = "AMR gene of another drug class",
          "other gene / locus" = "Other gene or locus", "unplaced" = "Not placed (accessory sequence)")
pal <- setNames(c("grey20", "grey50", "grey75", "grey90"), cats)   # greys only: darkest = known determinant

k <- read.delim("tables/C_kover_marker_known.tsv") |> filter(cv == "lineage_aware", !is.na(top), top != "") |>
  mutate(cat = factor(cats[category], cats), rep = factor(rep, rep_order), mechanism = factor(mechanism, names(mech_labels)))
n <- k |> count(mechanism, rep, name = "folds")
s <- k |> count(mechanism, rep, cat) |> group_by(mechanism, rep) |> mutate(share = n / sum(n)) |> ungroup()
top <- s |> filter(cat == cats[1])
p <- ggplot(s, aes(rep, share, fill = cat)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = top, aes(y = ifelse(share < 0.08, share + 0.035, share / 2), label = scales::percent(share, accuracy = 1),
                            colour = share < 0.08), size = 2.4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "grey10", `FALSE` = "white"), guide = "none") +
  geom_text(data = n, aes(rep, 1.03, label = paste0("n = ", folds)), inherit.aes = FALSE, size = 2, colour = "grey30") +
  facet_wrap(~mechanism, labeller = as_labeller(mech_labels)) +
  scale_fill_manual(values = pal, name = NULL) +
  scale_x_discrete(labels = rep_labels) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.06))) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "Strain-grouped folds (Kover top-ranked rule)") +
  theme_cabbage() + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
                          legend.position = "bottom", strip.text = element_text(face = "bold"))
dir.create("build/supp/figS_marker_identity", recursive = TRUE, showWarnings = FALSE)
save_figure(p, list(), "build/supp/figS_marker_identity", "FigS_marker_identity", width = 180, height = 95)
cat("saved\n")
