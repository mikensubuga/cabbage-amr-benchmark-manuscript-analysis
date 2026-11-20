# R6 robustness: within-cohort binomial GLMM for persistent misclassification
#   persistent_error ~ near_breakpoint + label + AST method + source database + collection era + (1 | species) + (1 | cohort)
# and the same for LightGBM error. Isolates with an informative MIC (data/derived/isolate_error_floor_robust.parquet).
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4)})
f <- read_parquet("data/derived/isolate_error_floor_robust.parquet",
                  col_select = c("species", "antibiotic", "y_true", "k", "consensus_error", "lgbm_error",
                                 "laboratory_typing_method", "database", "collection_year")) |>
  filter(!is.na(k)) |>
  mutate(cohort = paste(species, antibiotic),
         near = k %in% c(0, 1),
         label = factor(ifelse(y_true == 1, "resistant", "susceptible"), c("susceptible", "resistant")),
         method = relevel(factor(ifelse(is.na(laboratory_typing_method), "unknown", laboratory_typing_method)), "broth dilution"),
         db = sub("[|;].*", "", ifelse(is.na(database), "unknown", database)),
         db = relevel(factor(ifelse(db %in% names(sort(table(db), decreasing = TRUE))[1:6], db, "other")), "PATRIC"),
         yr = suppressWarnings(as.integer(collection_year)),
         era = relevel(factor(cut(yr, c(-Inf, 2009, 2014, 2019, Inf), c("<2010", "2010-14", "2015-19", "2020+")),
                              exclude = NULL), "2015-19"))
fit <- function(outcome) {
  m <- glmer(reformulate(c("near", "label", "method", "db", "era", "(1 | species)", "(1 | cohort)"), outcome), family = binomial, data = f,
             control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE), nAGQ = 0)
  co <- summary(m)$coefficients
  data.frame(outcome = outcome, term = rownames(co), OR = exp(co[, 1]),
             lo = exp(co[, 1] - 1.96 * co[, 2]), hi = exp(co[, 1] + 1.96 * co[, 2]), p = co[, 4])
}
res <- bind_rows(fit("consensus_error"), fit("lgbm_error"))
print(res |> filter(term != "(Intercept)"), digits = 3, row.names = FALSE)
write.table(res, "tables/F_robust_glmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
