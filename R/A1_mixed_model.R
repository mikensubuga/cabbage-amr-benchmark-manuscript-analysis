# A1 pooled mixed model: F1-macro ~ representation * mechanism, random intercepts
# for species and cohort; LightGBM only; one model per CV strategy.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lmerTest); library(emmeans)})
cells <- read_parquet("data/derived/analysis_cells.parquet") |>
  filter(model == "lightgbm") |>
  mutate(representation = factor(representation, c("unitigs", "gene_cn", "gene_pa", "variants")),
         mechanism = factor(mechanism, c("acquired", "mixed", "mutational")),
         cohort = paste(species, antibiotic))
out <- list()
for (cv in c("random", "lineage_aware")) {
  d <- filter(cells, cv_strategy == cv)
  m <- lmer(f1_macro ~ representation * mechanism + (1 | species) + (1 | cohort), data = d)
  cat("\n====", cv, "====\n"); print(anova(m))
  e <- emmeans(m, ~ representation | mechanism)
  ct <- contrast(e, method = "trt.vs.ctrl", ref = 1, reverse = TRUE, adjust = "holm")  # unitigs - other
  s <- summary(ct, infer = TRUE) |> as.data.frame() |> mutate(cv_strategy = cv)
  print(s[, c("contrast", "mechanism", "estimate", "lower.CL", "upper.CL", "p.value")], digits = 3)
  # equivalence: both CI bounds inside +-0.02 (90% CI = TOST at alpha 0.05)
  eq <- summary(ct, level = 0.90, infer = TRUE) |> as.data.frame()
  s$equiv_90CI_within_0.02 <- eq$lower.CL > -0.02 & eq$upper.CL < 0.02
  out[[cv]] <- s
}
write.table(bind_rows(out), "tables/A1_mixed_model_contrasts.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# Paired-difference model, fitted WITHIN each mechanism (mechanism and species are
# nearly confounded: 22/32 mutational cohorts are Mtb, so a joint model with a
# species random intercept is not identifiable in a useful way).
# D ~ 1 + (1|species); 90% CI inside +-0.02 = equivalence (TOST, alpha 0.05).
# Plus a species-cluster bootstrap of the pooled mean (resample species, then cohorts).
D <- read.delim("tables/A1_cohort_deltas.tsv") |>
  filter(model_sel == "lightgbm", comparison == "unitigs - gene_cn")
set.seed(20260928)
res <- list()
for (cv in c("random", "lineage_aware")) for (mk in c("acquired", "mixed", "mutational")) {
  d <- filter(D, cv_strategy == cv, mechanism == mk)
  nsp <- n_distinct(d$species)
  if (nsp >= 3) {
    m <- lmer(D ~ 1 + (1 | species), data = d)
    ci90 <- confint(m, parm = "(Intercept)", level = 0.90, method = "Wald")
    ci95 <- confint(m, parm = "(Intercept)", level = 0.95, method = "Wald")
    est <- fixef(m)[[1]]
  } else { est <- mean(d$D); ci90 <- ci95 <- matrix(NA, 1, 2) }
  sp <- split(d$D, d$species)
  boot <- replicate(5000, { s <- sample(names(sp), replace = TRUE); mean(unlist(lapply(sp[s], function(x) sample(x, replace = TRUE)))) })
  res[[paste(cv, mk)]] <- data.frame(cv_strategy = cv, mechanism = mk, n_cohorts = nrow(d), n_species = nsp,
    lmm_estimate = est, lmm_lower95 = ci95[1], lmm_upper95 = ci95[2], lmm_lower90 = ci90[1], lmm_upper90 = ci90[2],
    boot_mean = mean(d$D), boot_lower95 = quantile(boot, .025), boot_upper95 = quantile(boot, .975),
    boot_lower90 = quantile(boot, .05), boot_upper90 = quantile(boot, .95))
}
res <- bind_rows(res)
res$equivalent_lmm <- res$lmm_lower90 > -0.02 & res$lmm_upper90 < 0.02
res$equivalent_boot <- res$boot_lower90 > -0.02 & res$boot_upper90 < 0.02
print(res[, c("cv_strategy","mechanism","n_cohorts","n_species","lmm_estimate","lmm_lower90","lmm_upper90","boot_lower90","boot_upper90","equivalent_lmm","equivalent_boot")], digits = 3, row.names = FALSE)
write.table(res, "tables/A1_paired_difference_model.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
