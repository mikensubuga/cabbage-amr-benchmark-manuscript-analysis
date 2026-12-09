# Fig 1 (draft): benchmark overview.
# Fig 1 is the hand-drawn study-design schematic on its own (build/fig1/Fig1_study_design.png, from draw.io).
# This script makes Fig 2 (overview of results):
# (a) cohort map: cohorts per species by data tier (next to the species names) and species x drug class
# (b) all 16 configurations (model x representation): median and IQR of F1-macro, random vs strain-grouped CV
# (c) LightGBM (unitigs) F1-macro per cohort by species, random vs strain-grouped CV
# (d) where variation in performance comes from (variance components; symmetric grouping from review_r1/scripts/RR1_04_variance.R)
#     (dot size = isolate-drug pairs, colour = median % resistant, number = cohorts)
# No titles; panel descriptions are in manuscript/figure_legends.md.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggbeeswarm)})
source("R/theme_cabbage.R")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")

# ---- (b) cohort map -----------------------------------------------------------
coh <- read.delim("data/precomputed/R1_cohorts.tsv") |>
  mutate(cls = case_when(drug_class_broad %in% c("Macrolides", "Lincosamides") ~ "Macrolides /\nlincosamides",
                         drug_class_broad == "Anti-TB (first-line)" ~ "Anti-TB\nfirst-line",
                         drug_class_broad %in% c("Anti-TB (second-line)", "Anti-TB (novel)") ~ "Anti-TB second-\nline & novel",
                         drug_class_broad %in% c("Fosfomycin", "Nitrofurans", "Oxazolidinones", "Fusidanes", "Mupirocin") ~ "Other",
                         drug_class_broad == "Folate pathway inhibitors" ~ "Folate pathway\ninhibitors",
                         TRUE ~ drug_class_broad))
cls_order <- c("Beta-lactams", "Aminoglycosides", "Quinolones", "Folate pathway\ninhibitors", "Tetracyclines",
               "Macrolides /\nlincosamides", "Phenicols", "Polymyxins", "Rifamycins", "Anti-TB\nfirst-line",
               "Anti-TB second-\nline & novel", "Other")
mp <- coh |> group_by(species, cls) |> summarise(n_coh = n(), pairs = sum(n), pctR = median(pct_R), .groups = "drop") |>
  mutate(cls = factor(cls, cls_order), sp = factor(species, rev(sp_order)))
# number of cohorts printed to the right of each dot, offset by the dot's radius so labels never overlap circles
mp <- mp |> mutate(x = as.integer(cls), x_lab = x + 0.1 + 0.26 * sqrt(pairs / max(pairs)))
pb1 <- ggplot(mp, aes(x, sp)) +
  geom_point(aes(size = pairs, fill = pctR), shape = 21, colour = "grey30", stroke = 0.3) +
  geom_text(aes(x = x_lab, label = n_coh), size = 2, colour = "grey10", hjust = 0) +
  scale_size_area(max_size = 6.5, breaks = c(5000, 25000, 75000), labels = c("5k", "25k", "75k"), name = "Isolate–drug\npairs") +
  scale_x_continuous(breaks = seq_along(cls_order), labels = cls_order, limits = c(0.55, length(cls_order) + 0.6), expand = c(0, 0)) +
  scale_fill_gradientn(colours = grad_prev, limits = c(0, 100), name = "Median %\nresistant") +
  scale_y_discrete(labels = species_labels) +
  labs(x = NULL, y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(size = 6, lineheight = 0.9, angle = 40, hjust = 1),
                          panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
                          legend.title = element_text(size = 6.5), legend.text = element_text(size = 6))
# left bars: resistance labels per species by source (reviewer comment DR7: show labels, not cohort counts)
src <- read.delim("tables/R1_label_sources_by_species.tsv") |> select(sp, patric, cabbage_only) |>
  tidyr::pivot_longer(c(patric, cabbage_only), names_to = "source", values_to = "labels") |>
  mutate(sp = factor(sp, rev(sp_order)),
         source = factor(source, c("patric", "cabbage_only"), c("In PATRIC (BV-BRC)", "Only in CABBAGE")))
pb2 <- ggplot(src, aes(labels, sp, fill = source)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c("In PATRIC (BV-BRC)" = col_neutral_light, "Only in CABBAGE" = col_data), name = NULL) +
  scale_y_discrete(labels = species_labels) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)), breaks = c(0, 80000, 160000), labels = c("0", "80k", "160k")) +
  labs(x = "Labels", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), legend.key.size = unit(3, "mm"),
                          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

pd_inner <- (pb2 + (pb1 + theme(axis.text.y = element_blank())) + plot_layout(widths = c(1, 4.6), guides = "collect")) &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
        legend.key.width = unit(4, "mm"))
pd <- wrap_elements(full = pd_inner)  # one panel letter for the tier bars + cohort map

# ---- (c) performance landscape ---------------------------------------------
lg <- read_parquet("data/derived/analysis_cells.parquet") |> filter(model == "lightgbm", representation == "unitigs") |>
  mutate(sp = factor(species, rev(sp_order)), cv_strategy = factor(cv_strategy, c("random", "lineage_aware"), cv_labels))
md <- lg |> group_by(sp, cv_strategy) |> summarise(m = median(f1_macro), .groups = "drop")
pb <- ggplot(lg, aes(f1_macro, sp)) +
  geom_quasirandom(aes(fill = cv_strategy, group = cv_strategy), shape = 21, colour = "grey20", stroke = 0.25, size = 1.3,
                   orientation = "y", width = 0.17, dodge.width = 0.62, alpha = 0.85) +
  geom_point(data = md, aes(m, sp, group = cv_strategy), shape = "|", size = 5, colour = "black", position = position_dodge(width = 0.62)) +
  scale_fill_manual(values = c("white", col_lgbm), name = NULL) +
  scale_y_discrete(labels = species_labels) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.1)) +
  labs(x = "F1-macro (LightGBM, unitigs)", y = NULL,
       subtitle = "Each dot = one cohort; open = random CV,\nfilled = strain-grouped CV; bar = species median") +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

# ---- (b) all 16 configurations ----------------------------------------------------
mod_lab <- c(lightgbm = "LightGBM", kover = "Kover", random_forest = "Random forest", sgd_log_loss = "SGD logistic regression")
rep_lab <- c(unitigs = "unitigs", gene_cn = "gene copy no.", gene_pa = "gene P/A", variants = "short variants")
allc <- read_parquet("data/derived/analysis_cells.parquet") |> filter(model %in% names(mod_lab)) |>
  group_by(model, representation, cv_strategy) |>
  summarise(m = median(f1_macro), lo = quantile(f1_macro, 0.25), hi = quantile(f1_macro, 0.75), .groups = "drop") |>
  mutate(cfg = paste0(mod_lab[model], " · ", rep_lab[representation]),
         cv_strategy = factor(cv_strategy, c("random", "lineage_aware"), cv_labels))
ord <- allc |> filter(cv_strategy == cv_labels[["lineage_aware"]]) |> arrange(m) |> pull(cfg)
allc <- allc |> mutate(cfg = factor(cfg, ord))
# colour = model family (pal_model); open = random CV, filled = strain-grouped CV; bars = IQR
allc <- allc |> mutate(model = factor(model, names(mod_lab)),
                       fillv = ifelse(cv_strategy == cv_labels[["random"]], "white", pal_model[as.character(model)]))
dodge <- position_dodge(width = 0.55)
pall <- ggplot(allc, aes(m, cfg, group = cv_strategy)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = model, alpha = cv_strategy), height = 0, linewidth = 0.45, position = dodge) +
  geom_point(aes(colour = model, fill = I(fillv), shape = cv_strategy), stroke = 0.6, size = 1.7, position = dodge) +
  scale_colour_manual(values = pal_model, labels = mod_lab, name = NULL) +
  scale_alpha_manual(values = c(0.55, 1), guide = "none") +
  scale_shape_manual(values = c(21, 21), name = NULL,
                     guide = guide_legend(override.aes = list(fill = c("white", "grey40"), colour = "grey20"))) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.1)) +
  labs(x = "F1-macro (median and IQR across 150 cohorts)", y = NULL) +
  theme_cabbage() + theme(axis.text.y = element_text(size = 6), panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

# ---- (d) variance components (review round 1: symmetric grouping) -------------------------
# Source: review_r1/tables/RR1_Fig2d_source_data.tsv (RR1_04_variance.R). Each factor's share includes its interaction
# with the cohort; representation x model and evaluation x (representation, model) are shown separately.
lab_d <- c("Evaluation scheme (main + x cohort)" = "Evaluation scheme\n(random vs strain-grouped)",
           "Representation (main + x cohort)" = "Representation",
           "Model (main + x cohort)" = "Model",
           "What is predicted (species, cohort)" = "What is predicted\n(species, cohort)",
           "Evaluation x method" = "Evaluation scheme ×\nrepresentation, model",
           "Representation x model" = "Representation × model",
           "Residual" = "Residual")
vc <- read.delim("review_r1/tables/RR1_Fig2d_source_data.tsv", check.names = FALSE) |>
  transmute(group = unname(lab_d[group]), share = f1_macro) |>
  arrange(share) |> mutate(group = factor(group, group))
stopifnot(!anyNA(vc$group), abs(sum(vc$share) - 1) < 1e-9)
n_cells <- read.delim("review_r1/tables/RR1_04_variance_components.tsv") |> filter(metric == "f1_macro") |> pull(n_cells) |> unique()
pc <- ggplot(vc, aes(share, group)) +
  geom_col(aes(fill = grepl("^Evaluation scheme\n", group)), width = 0.62, show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = col_lineage, `FALSE` = col_neutral_light)) +
  geom_text(aes(label = scales::percent(share, accuracy = 1)), hjust = -0.2, size = 2.4, colour = "grey15") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.42), expand = expansion(mult = c(0, 0))) +
  labs(x = "Share of variance in F1-macro", y = NULL,
       subtitle = sprintf("Sources of variation in F1-macro\n(%s cells; crossed random effects)", scales::comma(n_cells))) +
  theme_cabbage() + theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), axis.text.y = element_text(size = 6.5))

pall <- pall + guides(shape = guide_legend(order = 2, override.aes = list(fill = c("white", "grey40"), colour = "grey20")),
                      colour = guide_legend(nrow = 2, order = 1, override.aes = list(shape = 21, fill = unname(pal_model), alpha = 1))) +
  theme(legend.position = "top", legend.justification = "left", legend.box = "vertical", legend.box.just = "left",
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(1.2, "mm"), legend.key.height = unit(3, "mm"))
fig <- pd / (pall | (pb + theme(legend.position = "none")) / pc + plot_layout(heights = c(1.5, 1))) +
  plot_layout(heights = c(1, 1.25)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 8))
save_figure(fig, list(a = pd_inner, b = pall, c = pb, d = pc), "build/fig2", "Fig2_overview", width = 180, height = 215,
            panel_sizes = list(a = c(180, 95), b = c(90, 110), c = c(90, 75), d = c(90, 55)))
cat("saved\n")
