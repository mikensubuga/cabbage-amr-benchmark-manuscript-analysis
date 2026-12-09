# RR1_04: variance decomposition regrouped symmetrically (review round 1, point M3). Copy of
# R/R1_variance_decomposition.R and the grouping in R/metric_robustness_models.R.
# Same crossed random-effects model per metric; the components are then grouped two ways:
#   published grouping (reproduction check, F1-macro: evaluation 42%, method 17%, cohort/species 16%, residual 11%,
#     cohort x method 14%)
#   symmetric grouping: each factor with its cohort interaction; representation and model on separate lines;
#     evaluation x method shown as its own line rather than assigned to either side.
# Reads data/derived/metric_cells.parquet and analysis_cells.parquet (read-only). Writes only to review_r1/tables/.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4); library(tidyr)})
W <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
OUT <- file.path(W, "review_r1", "tables")
metrics <- c("f1_macro", "balanced_accuracy", "mcc")
cells <- read_parquet(file.path(W, "data/derived/metric_cells.parquet")) |>
  filter(model %in% c("lightgbm", "random_forest", "sgd_log_loss", "kover")) |>
  mutate(cohort = paste(species, antibiotic))

published <- function(c) case_when(grepl("cv_strategy", c) ~ "Evaluation scheme and its interactions",
                                   c %in% c("cohort:representation", "cohort:model") ~ "Method effects that differ between cohorts",
                                   c %in% c("model", "representation", "representation:model") ~ "Method overall",
                                   c %in% c("species", "cohort") ~ "What is predicted (species, cohort)",
                                   TRUE ~ "Residual")
symmetric <- function(c) case_when(c %in% c("cv_strategy", "cohort:cv_strategy") ~ "Evaluation scheme (main + x cohort)",
                                   c %in% c("representation", "cohort:representation") ~ "Representation (main + x cohort)",
                                   c %in% c("model", "cohort:model") ~ "Model (main + x cohort)",
                                   c == "representation:model" ~ "Representation x model",
                                   c %in% c("representation:cv_strategy", "model:cv_strategy") ~ "Evaluation x method",
                                   c %in% c("species", "cohort") ~ "What is predicted (species, cohort)",
                                   TRUE ~ "Residual")
comp <- bind_rows(lapply(metrics, function(m) {
  d <- cells |> mutate(y = .data[[m]])
  fit <- lmer(y ~ 1 + (1 | species) + (1 | cohort) + (1 | representation) + (1 | model) + (1 | cv_strategy) +
                (1 | representation:model) + (1 | cohort:representation) + (1 | cohort:model) + (1 | cohort:cv_strategy) +
                (1 | representation:cv_strategy) + (1 | model:cv_strategy), data = d, control = lmerControl(optimizer = "bobyqa"))
  as.data.frame(VarCorr(fit)) |> transmute(component = grp, variance = vcov) |>
    mutate(share = variance / sum(variance), metric = m, n_cells = nrow(d),
           group_published = published(component), group_symmetric = symmetric(component))
}))
write.table(comp, file.path(OUT, "RR1_04_variance_components.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

pub <- comp |> group_by(metric, group = group_published) |> summarise(share = sum(share), .groups = "drop") |> mutate(grouping = "published")
sym <- comp |> group_by(metric, group = group_symmetric) |> summarise(share = sum(share), .groups = "drop") |> mutate(grouping = "symmetric")
# symmetric totals, for the text: evaluation side vs method side (evaluation x method reported separately)
tot <- comp |> mutate(group = case_when(group_symmetric == "Evaluation scheme (main + x cohort)" ~ "TOTAL evaluation (main + x cohort)",
                                        group_symmetric %in% c("Representation (main + x cohort)", "Model (main + x cohort)", "Representation x model") ~ "TOTAL method (representation, model, their interaction, x cohort)",
                                        TRUE ~ NA_character_)) |>
  filter(!is.na(group)) |> group_by(metric, group) |> summarise(share = sum(share), .groups = "drop") |> mutate(grouping = "symmetric totals")
grouped <- bind_rows(pub, sym, tot)
write.table(grouped, file.path(OUT, "RR1_04_variance_grouped.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Fig. 2d Source Data (new file; Source_Data.xlsx is not touched): symmetric grouping, F1-macro, plus the other metrics
src <- sym |> select(metric, group, share) |> pivot_wider(names_from = metric, values_from = share) |>
  arrange(-f1_macro)
write.table(src, file.path(OUT, "RR1_Fig2d_source_data.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

cat("== components (F1-macro) ==\n"); print(filter(comp, metric == "f1_macro") |> select(component, share) |> arrange(-share), digits = 3, row.names = FALSE)
cat("\n== grouped ==\n"); print(as.data.frame(pivot_wider(grouped, names_from = metric, values_from = share)), digits = 3, row.names = FALSE)
