# Metric robustness: refit the two key mixed models with F1-macro, balanced accuracy and MCC.
# (1) R3: matched strain gap ~ match * model + |%R-50| + log10(n lineages) + (1|species) + (1|cohort)
#     (as R/C_mixed_model.R, model 2); contrast matched - not matched per model.
# (2) R1: crossed random-effects variance decomposition of cell-level performance (as R/R1_variance_decomposition.R).
# Inputs from scripts/60_metric_robustness.py. Outputs: tables/M_R3_match_contrast.tsv, tables/M_R1_variance.tsv
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lmerTest); library(emmeans); library(lme4)})
metrics <- c("f1_macro", "balanced_accuracy", "mcc")

g <- read.delim("data/derived/metric_gaps.tsv") |>
  filter(!is.na(gap)) |>
  mutate(cohort = paste(species, antibiotic), imb = abs(pct_R - 50) / 50, log_n = log10(n_clusters),
         match = as.logical(match), model = relevel(factor(model), "lightgbm"))
r3 <- bind_rows(lapply(metrics, function(m) {
  fit <- lmer(gap ~ match * model + imb + log_n + (1 | species) + (1 | cohort), data = filter(g, metric == m))
  a <- anova(fit)
  e <- as.data.frame(summary(contrast(emmeans(fit, ~ match | model), "revpairwise"), infer = TRUE))
  e |> transmute(metric = m, model, contrast, estimate, lower.CL, upper.CL, p.value,
                 F_match_model = a["match:model", "F value"], p_match_model = a["match:model", "Pr(>F)"])
}))
write.table(r3, "tables/M_R3_match_contrast.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(r3, digits = 3)

cells <- read_parquet("data/derived/metric_cells.parquet") |>
  filter(model %in% c("lightgbm", "random_forest", "sgd_log_loss", "kover")) |>
  mutate(cohort = paste(species, antibiotic))
grp <- function(component) case_when(grepl("cv_strategy", component) ~ "Evaluation scheme and its interactions",
                                     component %in% c("cohort:representation", "cohort:model") ~ "Method effects that differ between cohorts",
                                     component %in% c("model", "representation", "representation:model") ~ "Method overall",
                                     component %in% c("species", "cohort") ~ "What is predicted (species, cohort)",
                                     TRUE ~ "Residual")
r1 <- bind_rows(lapply(metrics, function(m) {
  d <- cells |> mutate(y = .data[[m]])
  fit <- lmer(y ~ 1 + (1 | species) + (1 | cohort) + (1 | representation) + (1 | model) + (1 | cv_strategy) +
                (1 | representation:model) + (1 | cohort:representation) + (1 | cohort:model) + (1 | cohort:cv_strategy) +
                (1 | representation:cv_strategy) + (1 | model:cv_strategy), data = d, control = lmerControl(optimizer = "bobyqa"))
  as.data.frame(VarCorr(fit)) |> transmute(component = grp, variance = vcov) |>
    mutate(share = variance / sum(variance), group = grp(component)) |>
    group_by(group) |> summarise(share = sum(share), .groups = "drop") |> mutate(metric = m, n_cells = nrow(d))
}))
write.table(r1, "tables/M_R1_variance.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(tidyr::pivot_wider(r1 |> select(-n_cells), names_from = metric, values_from = share), digits = 2)
