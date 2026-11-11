# R1: where does variation in performance come from? Crossed random-effects model of cell-level F1-macro
# (150 cohorts x 4 representations x 4 ML models x 2 CV strategies = 4,800 cells, minus 8 strain-grouped Kover cells that
# could not run); variance components as shares.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4)})
d <- read_parquet("data/derived/analysis_cells.parquet") |>
  filter(model %in% c("lightgbm", "random_forest", "sgd_log_loss", "kover")) |>
  mutate(cohort = paste(species, antibiotic))
m <- lmer(f1_macro ~ 1 + (1 | species) + (1 | cohort) + (1 | representation) + (1 | model) + (1 | cv_strategy) +
            (1 | representation:model) + (1 | cohort:representation) + (1 | cohort:model) + (1 | cohort:cv_strategy) +
            (1 | representation:cv_strategy) + (1 | model:cv_strategy), data = d,
          control = lmerControl(optimizer = "bobyqa"))
vc <- as.data.frame(VarCorr(m)) |> transmute(component = grp, variance = vcov) |> mutate(share = variance / sum(variance), n_cells = nrow(d)) |> arrange(-share)
print(vc, digits = 3, row.names = FALSE)
write.table(vc, "tables/R1_variance_components.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
