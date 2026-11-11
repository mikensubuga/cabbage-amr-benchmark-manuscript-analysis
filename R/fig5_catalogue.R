# Fig 5 (storyline B): machine learning vs curated catalogues.
# (a) per-cohort F1-macro, ResFinder (x) vs LightGBM-unitigs (y), covered cohorts, both CVs
# (b) share of covered cohorts where ML is better / within 0.02 / catalogue better, by species x CV
# (c) N. gonorrhoeae: AMRrules vs ResFinder vs LightGBM-unitigs per drug
# (d) cohorts with no usable catalogue call: ML performance
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
pal_out <- c("ML better" = col_lgbm, "Within ±0.02" = "grey80", "Catalogue better" = col_catalogue)  # validated pair
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")

d <- read.delim("tables/B_ml_vs_resfinder_by_cohort.tsv") |>
  mutate(cv_strategy = factor(cv_strategy, names(cv_labels)), mechanism = factor(mechanism, names(mech_labels)))
cov <- filter(d, coverage_class == "covered")

# (a)
nA <- cov |> group_by(cv_strategy) |>
  summarise(lab = sprintf("median Δ = %+.3f\nML better: %d  |  catalogue better: %d  (of %d)",
                          median(D_ml_lgbm_unitigs), sum(D_ml_lgbm_unitigs > 0.02), sum(D_ml_lgbm_unitigs < -0.02), n()))
pa <- ggplot(cov, aes(resfinder, ml_lgbm_unitigs)) +
  geom_ribbon(data = data.frame(x = c(0, 1.05)), aes(x = x, ymin = x - 0.02, ymax = x + 0.02), inherit.aes = FALSE, fill = "grey88") +
  geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = 0.3) +
  geom_point(aes(fill = mechanism), shape = 21, colour = "white", stroke = 0.3, size = 1.9, alpha = 0.9) +
  geom_text(data = nA, aes(x = 1.02, y = 0.32, label = lab), hjust = 1, vjust = 0, size = 2.2, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_fill_manual(values = pal_mech, labels = mech_labels, name = NULL) +
  coord_equal(xlim = c(0, 1.02), ylim = c(0.3, 1.02)) +
  labs(x = "ResFinder F1-macro", y = "Machine learning F1-macro\n(LightGBM, unitigs)",
       subtitle = "Each point = one cohort in which ResFinder calls resistance for the drug (n = 135)\nAbove the diagonal = machine learning better; grey band = within ±0.02") +
  theme_cabbage() + theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

# (b)
shr <- bind_rows(cov, mutate(cov, species = "All species")) |>
  mutate(outcome = case_when(D_ml_lgbm_unitigs > 0.02 ~ "ML better", D_ml_lgbm_unitigs < -0.02 ~ "Catalogue better",
                             TRUE ~ "Within ±0.02"),
         outcome = factor(outcome, names(pal_out)),
         sp = factor(species, rev(c(sp_order, "All species")))) |>
  count(cv_strategy, sp, outcome) |> group_by(cv_strategy, sp) |> mutate(share = n / sum(n), N = sum(n)) |> ungroup()
splab <- c(species_labels, "All species" = "All species")
nlab <- shr |> distinct(cv_strategy, sp, N)
pb <- ggplot(shr, aes(share, sp, fill = outcome)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.4) +
  geom_text(data = nlab, aes(x = 1.02, y = sp, label = N), inherit.aes = FALSE, hjust = 0, size = 2.1, colour = "grey30") +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_fill_manual(values = pal_out, name = NULL) +
  scale_y_discrete(labels = splab) +
  scale_x_continuous(labels = c("0", "50%", "100%"), breaks = c(0, .5, 1), expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Share of catalogue-covered cohorts (n at right)", y = NULL,
       subtitle = "Outcome of LightGBM-unitigs vs ResFinder per cohort") +
  theme_cabbage() + theme(axis.text.y = element_text(face = "italic"), panel.grid.major.x = element_blank(), panel.spacing.x = unit(5, "mm"))

# (c) N. gonorrhoeae
ng <- read.delim("tables/B_ngonorrhoeae_amrrules.tsv") |>
  pivot_longer(c(amrrules, resfinder, lightgbm), names_to = "method", values_to = "f1") |>
  mutate(method = factor(method, c("lightgbm", "resfinder", "amrrules"), c("LightGBM (unitigs)", "ResFinder", "AMRrules")),
         cv_strategy = factor(cv_strategy, names(cv_labels)))
pc <- ggplot(ng, aes(f1, antibiotic, shape = method, colour = method)) +
  geom_line(aes(group = antibiotic), colour = "grey80", linewidth = 0.4) +
  geom_point(size = 2.2, stroke = 0.8, fill = "white") +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_shape_manual(values = c(16, 2, 15), name = NULL) +
  scale_colour_manual(values = c(col_lgbm, col_catalogue, "grey20"), name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "F1-macro", y = NULL, subtitle = expression(paste(italic("N. gonorrhoeae"), ": ML vs rule-based tools"))) +
  theme_cabbage() + theme(legend.position = "bottom", legend.direction = "vertical", panel.spacing.x = unit(4, "mm"))

# (d) no usable catalogue call
un <- d |> filter(coverage_class != "covered") |>
  select(species, antibiotic, cv_strategy, coverage_class, ml = ml_lgbm_unitigs) |>
  mutate(lab = paste0(species_labels[species], " – ", gsub("_", " ", antibiotic)))
ord <- un |> filter(cv_strategy == "random") |> arrange(ml) |> pull(lab)
un$lab <- factor(un$lab, ord)
unw <- un |> pivot_wider(names_from = cv_strategy, values_from = ml)
pd <- ggplot(unw, aes(y = lab)) +
  geom_segment(aes(x = lineage_aware, xend = random, yend = lab), colour = "grey60", linewidth = 0.5) +
  geom_point(aes(x = random), shape = 21, fill = "white", colour = "grey20", size = 1.9) +
  geom_point(aes(x = lineage_aware), shape = 21, fill = col_lgbm, colour = "grey10", size = 2) +
  geom_vline(xintercept = 0.5, colour = "grey55", linetype = "dashed", linewidth = 0.3) +
  scale_x_continuous(limits = c(0.4, 1), breaks = seq(0.4, 1, 0.1)) +
  labs(x = "LightGBM (unitigs) F1-macro", y = NULL,
       subtitle = "Cohorts where ResFinder makes no resistance call (n = 15)\nopen = random CV, filled = strain-grouped CV; dashed = one-class prediction") +
  theme_cabbage() + theme(axis.text.y = element_text(size = 6.3))

fig <- pa / (pb + pc + plot_layout(widths = c(1.15, 1))) / pd + plot_layout(heights = c(1.15, 1, 0.9)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc, d = pd), "build/fig5", "Fig5_catalogue", width = 180, height = 240,
            panel_sizes = list(a = c(180, 90), b = c(100, 80), c = c(85, 80), d = c(180, 75)))
cat("saved\n")
