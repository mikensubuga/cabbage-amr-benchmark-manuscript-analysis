# RR1_02: representation x mechanism mixed model (review round 1, point M1). Copy of R/A1_mixed_model.R
# (first block only). LightGBM, F1-macro ~ representation * mechanism + (1|species) + (1|cohort), per CV scheme,
# on the full data (reproduction check: strain-grouped interaction F(6, 441) = 80.8) and without M. tuberculosis.
# Reads data/derived/analysis_cells.parquet (read-only). Writes only to review_r1/tables/.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lmerTest); library(emmeans)})
W <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
OUT <- file.path(W, "review_r1", "tables")
cells <- read_parquet(file.path(W, "data/derived/analysis_cells.parquet")) |>
  filter(model == "lightgbm") |>
  mutate(representation = factor(representation, c("unitigs", "gene_cn", "gene_pa", "variants")),
         mechanism = factor(mechanism, c("acquired", "mixed", "mutational")),
         cohort = paste(species, antibiotic))
anov <- list(); ctr <- list()
for (subset in c("full", "noMtb")) for (cv in c("random", "lineage_aware")) {
  d <- filter(cells, cv_strategy == cv)
  if (subset == "noMtb") d <- filter(d, species != "Mycobacterium_tuberculosis")
  m <- lmer(f1_macro ~ representation * mechanism + (1 | species) + (1 | cohort), data = d)
  a <- anova(m)
  cat("\n====", subset, cv, "====\n"); print(a)
  anov[[paste(subset, cv)]] <- data.frame(subset = subset, cv_strategy = cv, term = rownames(a), as.data.frame(a),
                                          n_cells = nrow(d), n_cohorts = n_distinct(d$cohort), n_species = n_distinct(d$species))
  e <- emmeans(m, ~ representation | mechanism)
  ct <- contrast(e, method = "trt.vs.ctrl", ref = 1, reverse = TRUE, adjust = "holm")   # unitigs - other
  s <- summary(ct, infer = TRUE) |> as.data.frame() |> mutate(subset = subset, cv_strategy = cv)
  eq <- summary(ct, level = 0.90, infer = TRUE) |> as.data.frame()
  s$equiv_90CI_within_0.02 <- eq$lower.CL > -0.02 & eq$upper.CL < 0.02
  print(s[, c("contrast", "mechanism", "estimate", "lower.CL", "upper.CL", "p.value")], digits = 3)
  ctr[[paste(subset, cv)]] <- s
}
write.table(bind_rows(anov), file.path(OUT, "RR1_02_A1_anova.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(bind_rows(ctr), file.path(OUT, "RR1_02_A1_contrasts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
