# Panel source for Fig. 7 (R/main_fig_limits.R).
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# Fig 8: what limits prediction on unseen strains. LightGBM, strain-grouped CV.
# (a) missed resistant isolates with an MIC by limiting factor and species (error attribution, scripts/34; unitigs)
# (b) learning curves for four cohorts (scripts/33, 36; representation matching the mechanism): strain diversity kept vs
#     reduced at the same training size
# (c) predicted probability of resistance by isolate group in the SHAP runs (unitigs; base value + summed SHAP; scripts/42)
# (d) strain concentration of missed resistant isolates with vs without a known determinant (unitigs; scripts/44)
# Promoted from R/sample_fig8_limits.R on 2026-10-20; replaces the earlier "where resistance is missed" figure
# (R/archive_fig8_where_missed_pre_2026-10-20.R).
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(ggbeeswarm); library(patchwork)})
source("R/theme_cabbage.R")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")
ital <- function(x) { out <- lapply(x, function(s) if (s %in% species_labels) bquote(italic(.(s))) else s); do.call(expression, out) }

# (a) attribution -------------------------------------------------------------------------------
pal_cls <- c("label conflict" = "#5B1A18", "borderline" = "#F1BB7B", "determinant missed" = "#02401B",
             "lineage gap" = col_lineage, "lineage-atypical" = col_lineage_light, "unexplained" = "grey80")
cls_lab <- c("label conflict" = "Labels: MIC contradicts label", "borderline" = "Labels: borderline MIC",
             "determinant missed" = "Methods: known determinant present", "lineage gap" = "Data: correct when relatives in training",
             "lineage-atypical" = "Data/biology: atypical, no determinant", "unexplained" = "Unexplained")
A <- read.delim("tables/EA_feasibility_vme.tsv") |> filter(scope == "errors with an MIC", cv == "lineage", !grepl("^mech", stratum)) |>
  mutate(stratum = ifelse(stratum %in% names(species_labels), species_labels[stratum], stratum),
         stratum = factor(stratum, rev(c("All species", species_labels[sp_order]))), cls = factor(cls, rev(names(pal_cls))))
nA <- A |> distinct(stratum, n_errors)
pa <- ggplot(A, aes(share, stratum, fill = cls)) + geom_col(width = 0.75, colour = "white", linewidth = 0.15) +
  geom_text(data = nA, aes(x = 1.01, y = stratum, label = scales::comma(n_errors)), inherit.aes = FALSE, hjust = 0, size = 1.9, colour = "grey30") +
  scale_fill_manual(values = pal_cls, labels = cls_lab, breaks = names(pal_cls), name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) + scale_y_discrete(labels = ital) +
  labs(x = "Missed resistant isolates with an MIC (unseen strains)", y = NULL) +
  theme_cabbage() + theme(legend.position = "right", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 5.8))

# (b) learning curves, four patterns ------------------------------------------------------------
pick <- tibble::tribble(~species, ~antibiotic, ~pattern,
  "Mycobacterium_tuberculosis", "rifampicin", "Plateau, high",
  "Klebsiella_pneumoniae", "ceftazidime", "Diversity matters",
  "Mycobacterium_tuberculosis", "moxifloxacin", "Plateau, low",
  "Mycobacterium_tuberculosis", "linezolid", "Still rising")
L <- read.delim("tables/LC_all_results.tsv") |> filter(two_class %in% c(TRUE, "True")) |> inner_join(pick, by = c("species", "antibiotic"))
full <- L |> filter(scheme == "full")
L2 <- bind_rows(L |> filter(scheme != "full"), full |> mutate(scheme = "isolates"), full |> mutate(scheme = "lineages")) |>
  group_by(pattern, species, antibiotic, scheme, frac) |> summarise(n = mean(n_train), m = mean(f1_macro), .groups = "drop") |>
  mutate(title = factor(paste0("italic('", species_labels[species], "')~", antibiotic),
                        unique(paste0("italic('", species_labels[pick$species], "')~", pick$antibiotic))),
         scheme = factor(scheme, c("isolates", "lineages"), c("Strain diversity kept", "Strain diversity reduced")))
pb <- ggplot(L2, aes(n, m, colour = scheme)) + geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_wrap(~title, nrow = 1, scales = "free_x", labeller = label_parsed) + scale_x_log10(labels = scales::comma) +
  coord_cartesian(ylim = c(0.45, 1)) + scale_colour_manual(values = c("grey25", col_lineage_light), name = "Same training size:") +
  labs(x = "Training isolates (log scale)", y = "F1-macro") +
  theme_cabbage() + theme(legend.position = "bottom", strip.text = element_text(size = 5.8, lineheight = 0.9),
                          legend.title = element_text(size = 6), panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))

# (c) predicted probability of resistance by isolate group (SHAP runs: base value + summed SHAP) ---------------------
gl <- c("R correct" = "Resistant, called resistant", "R missed, known determinant" = "Resistant, missed,\nknown determinant present",
        "R missed, unexplained" = "Resistant, missed,\nno catalogued determinant", "S correct" = "Susceptible, called susceptible")
Q <- read.delim("tables/Q6_shap_by_isolate.tsv", check.names = FALSE) |> filter(cv == "lineage_aware", group %in% names(gl)) |>
  mutate(logit = pmin(pmax(base + total, -20), 20), group = factor(gl[group], rev(gl)))
Qm <- Q |> group_by(group) |> summarise(m = median(logit), n = n(), .groups = "drop") |>
  mutate(p = plogis(m), lab = ifelse(p < 1e-4, "<0.01%", ifelse(p > 0.9999, ">99.99%", paste0(signif(100 * p, 2), "%"))))
brk <- qlogis(c(0.0001, 0.5, 0.9999))
pc <- ggplot(Q, aes(logit, group)) + geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3, linetype = "dashed") +
  geom_quasirandom(orientation = "y", size = 0.2, alpha = 0.3, colour = "grey45", stroke = 0, width = 0.33) +
  geom_point(data = Qm, aes(m, group), shape = 23, size = 2.2, fill = col_lgbm, colour = "grey10") +
  geom_text(data = Qm, aes(m, group, label = lab), nudge_y = 0.42, size = 1.9, colour = "grey10") +
  scale_x_continuous(breaks = brk, labels = c("0.01%", "50%", "99.99%")) +
  scale_y_discrete(labels = function(x) paste0(x, " (", Qm$n[match(x, Qm$group)], ")")) +
  labs(x = "Predicted probability of resistance\n(log-odds scale; dashed line = 50%)", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(size = 5.6), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

# (d) strain concentration ----------------------------------------------------------------------
U <- read.delim("tables/UC_clustering_by_cohort.tsv") |> filter(group %in% c("missed, known determinant", "missed, uncatalogued")) |>
  mutate(group = factor(group, c("missed, known determinant", "missed, uncatalogued"), c("With a known\ndeterminant", "No catalogued\ndeterminant")),
         sig = q < 0.05)
pd <- ggplot(U, aes(group, log2(ratio))) + geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  geom_quasirandom(aes(colour = sig), size = 0.8, width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, colour = "grey10", linewidth = 0.35) +
  scale_colour_manual(values = c(`TRUE` = "#02401B", `FALSE` = "grey70"), labels = c(`TRUE` = "q < 0.05", `FALSE` = "n.s."), name = NULL) +
  scale_y_continuous(breaks = -3:2, labels = function(b) ifelse(b < 0, paste0("1/", 2^-b), 2^b)) +
  labs(x = "Missed resistant isolates", y = "Strains occupied, fold relative\nto random resistant isolates") +
  theme_cabbage() + theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))
