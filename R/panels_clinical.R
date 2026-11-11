# Panel source for Figs 6 and 7 (R/main_fig_clinical_breakpoint.R, R/main_fig_limits.R).
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# Fig 6 (storyline E): clinical error profile.
# (a) VME vs ME per cohort, LightGBM-unitigs, with point-estimate strict and relaxed target boxes; inset counts include the FDA rule
# (b) cohorts meeting the relaxed target by method / decision rule
# (c) VME vs number of resistant isolates
# (d) M. tuberculosis: sensitivity and specificity per drug vs the WHO TPP minimal requirements (drug-specific)
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
mech_labels <- c(acquired = "Acquired", mixed = "Mixed", mutational = "Mutational")
e <- read.delim("tables/E_error_rates_default.tsv") |>
  mutate(cv_strategy = factor(cv_strategy, names(cv_labels)), mechanism = factor(mechanism, names(mech_labels)))
lg <- filter(e, config == "LightGBM unitigs")
as_lgl <- function(d) mutate(d, across(starts_with("pass"), ~ .x %in% c("True", "TRUE", TRUE)))
e <- as_lgl(e)
lg <- filter(e, config == "LightGBM unitigs")
sq <- scales::trans_new("sqrt0", function(x) sqrt(pmax(x, 0)), function(x) x^2)

# (a)
cnt <- lg |> group_by(cv_strategy) |>
  summarise(lab = sprintf("median VME %.1f%%, ME %.1f%%\nFDA criteria met: %d / %d\nVME ≤ 1.5%%, ME ≤ 3%% (point): %d / %d\nrelaxed (5%%/5%%) met: %d / %d",
                          100 * median(VME), 100 * median(ME), sum(pass_fda), n(), sum(pass_strict), n(), sum(pass_relaxed), n()))
pa <- ggplot(lg, aes(ME, VME)) +
  annotate("rect", xmin = 0, xmax = 0.05, ymin = 0, ymax = 0.05, fill = "grey90") +
  annotate("rect", xmin = 0, xmax = 0.03, ymin = 0, ymax = 0.015, fill = "grey70") +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linetype = "dashed", linewidth = 0.3) +
  geom_point(aes(fill = mechanism), shape = 21, colour = "white", stroke = 0.3, size = 1.8, alpha = 0.9) +
  geom_text(data = cnt, aes(x = 0.6, y = 0.9, label = lab), hjust = 1, vjust = 1, size = 2.2, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_x_continuous(trans = sq, breaks = c(0, 0.015, 0.05, 0.1, 0.25, 0.5), labels = scales::percent, limits = c(0, 0.62)) +
  scale_y_continuous(trans = sq, breaks = c(0, 0.015, 0.05, 0.1, 0.25, 0.5, 1), labels = scales::percent, limits = c(0, 1)) +
  scale_fill_manual(values = pal_mech, labels = mech_labels, name = NULL) +
  labs(x = "Major errors (susceptible called resistant)", y = "Very major errors\n(resistant called susceptible)",
       subtitle = "LightGBM (unitigs), one point per cohort, square-root axes\nDark box = strict target (VME ≤ 1.5%, ME ≤ 3%); light box = relaxed target (both ≤ 5%)\nAbove the dashed line = more very major than major errors") +
  theme_cabbage()

# (b)
th <- read.delim("tables/E_threshold_rules.tsv") |> filter(representation == "unitigs") |> as_lgl()
comb <- read.delim("tables/E_resfinder_or_ml.tsv") |> as_lgl()
rf <- filter(e, config == "resfinder")
pc <- bind_rows(
  th |> group_by(cv_strategy, rule) |> summarise(met = sum(pass_relaxed), n = n(), .groups = "drop") |>
    mutate(method = recode(rule, default = "LightGBM, threshold 0.5", youden = "LightGBM, balanced threshold",
                           vme_capped = "LightGBM, threshold capping VME")),
  rf |> group_by(cv_strategy) |> summarise(met = sum(pass_relaxed), n = n()) |> mutate(method = "ResFinder"),
  comb |> group_by(cv_strategy) |> summarise(met = sum(pass_relaxed), n = n()) |> mutate(method = "ResFinder or LightGBM")) |>
  mutate(method = factor(method, rev(c("LightGBM, threshold 0.5", "LightGBM, balanced threshold", "LightGBM, threshold capping VME",
                                       "ResFinder", "ResFinder or LightGBM"))),
         cv_strategy = factor(cv_strategy, names(cv_labels)))
pb <- ggplot(pc, aes(met, method)) +
  geom_col(fill = "grey45", width = 0.65) +
  geom_text(aes(label = sprintf("%d / %d", met, n)), hjust = -0.15, size = 2.2, colour = "grey20") +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_x_continuous(limits = c(0, 42), expand = expansion(mult = c(0, 0))) +
  labs(x = "Cohorts meeting the relaxed target (VME and ME ≤ 5%)", y = NULL,
       subtitle = "Thresholds chosen on the other folds only (no leakage)") +
  theme_cabbage() + theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), panel.grid.major.y = element_blank())

# (c)
pcx <- ggplot(lg, aes(n_R, VME)) +
  geom_point(aes(fill = mechanism), shape = 21, colour = "white", stroke = 0.3, size = 1.7, alpha = 0.9) +
  geom_smooth(method = "loess", span = 1, se = FALSE, colour = "grey25", linewidth = 0.6, formula = y ~ x) +
  facet_wrap(~cv_strategy, labeller = as_labeller(cv_labels)) +
  scale_x_log10(breaks = c(100, 300, 1000, 3000, 10000), labels = scales::comma) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = pal_mech, guide = "none") +
  labs(x = "Resistant isolates in cohort (log scale)", y = "Very major errors",
       subtitle = "Each doubling of resistant isolates: odds of a very major error ×0.76 (random) / ×0.61 (strain-grouped)") +
  theme_cabbage()

# (d) Mtb: sensitivity and specificity per drug against the WHO TPP minimal requirements (drug-specific).
# Drug label carries its sensitivity target; tick = target (specificity target 98% for every drug with a target).
tb <- e |> filter(species == "Mycobacterium_tuberculosis", cv_strategy == "lineage_aware", config %in% c("LightGBM unitigs", "resfinder")) |>
  mutate(method = recode(config, `LightGBM unitigs` = "LightGBM (unitigs)", resfinder = "ResFinder"),
         tlab = case_when(who_sens_target == 0.95 ~ "> 95%", who_sens_target == 0.90 ~ "> 90%",
                          who_sens_target == 0.80 ~ "≥ 80%", TRUE ~ "no WHO target"),
         drug = paste0(gsub("_", " ", antibiotic), "  (", tlab, ")"),
         grp = ifelse(is.na(who_sens_target), 9, -who_sens_target), Sensitivity = 1 - VME, Specificity = 1 - ME)
ord <- tb |> filter(method == "LightGBM (unitigs)") |> arrange(desc(grp), Sensitivity) |> pull(drug)
tbl <- tb |> pivot_longer(c(Sensitivity, Specificity), names_to = "metric", values_to = "v") |> mutate(drug = factor(drug, unique(ord)))
tgt <- tb |> filter(!is.na(who_sens_target)) |> distinct(drug, who_sens_target) |>
  transmute(drug = factor(drug, unique(ord)), Sensitivity = who_sens_target, Specificity = 0.98) |>
  pivot_longer(c(Sensitivity, Specificity), names_to = "metric", values_to = "v")
n_none <- sum(is.na(tb$who_sens_target[tb$method == "LightGBM (unitigs)"]))
pd <- ggplot(tbl, aes(v, drug)) +
  geom_hline(yintercept = n_none + 0.5, colour = "grey60", linewidth = 0.3, linetype = "dashed") +
  geom_line(aes(group = drug), colour = "grey80", linewidth = 0.3) +
  geom_point(data = tgt, shape = "|", size = 3.6, colour = "grey15") +
  geom_point(aes(shape = method, colour = method), size = 1.7, stroke = 0.7) +
  facet_wrap(~metric, scales = "free_x") +
  scale_shape_manual(values = c(16, 2), name = NULL) + scale_colour_manual(values = c(col_lgbm, col_catalogue), name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = NULL, y = NULL) +
  theme_cabbage() + theme(legend.position = "bottom", axis.text.y = element_text(size = 6),
                          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
