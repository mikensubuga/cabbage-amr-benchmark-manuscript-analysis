# RR1_03: matched-representation models (review round 1, points M1 and M4). Copy of R/C_mixed_model.R,
# models (2) and (5) only.
#  (2) loss on unseen strains: gap ~ match * model + imb + log_n + (1|species) + (1|cohort)
#      full data (reproduction check: matched - mismatched = -0.115 LightGBM, -0.114 Kover, -0.104 random forest, -0.039 SGD)
#      and without M. tuberculosis.
#  (5) Fig. 4c: Kover top rule is a known determinant ~ match + rep + (1|species) + (1|cohort), binomial GLMM, strain-grouped
#      full data (reproduction check: OR 43.8, 95% CI 29.9-64.1; 1,739 vs 911 folds; 54.6% vs 13.9%),
#      without M. tuberculosis, and (POST-HOC SENSITIVITY) acquired and mutational cohorts only.
# Reads tables/C_matched_gaps.tsv and tables/C_kover_marker_known.tsv (read-only). Writes only to review_r1/tables/.
suppressPackageStartupMessages({library(dplyr); library(lmerTest); library(emmeans); library(lme4)})
W <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
OUT <- file.path(W, "review_r1", "tables")
MTB <- "Mycobacterium_tuberculosis"
MATCH <- list(acquired = c("gene_pa", "gene_cn", "unitigs"), mutational = c("variants", "unitigs"), mixed = "unitigs")

# ---- (2) loss on unseen strains -------------------------------------------------------------------------------
g0 <- read.delim(file.path(W, "tables/C_matched_gaps.tsv")) |>
  filter(model %in% c("lightgbm", "random_forest", "sgd_log_loss", "kover")) |>
  mutate(cohort = paste(species, antibiotic), imb = abs(pct_R - 50) / 50, log_n = log10(n_clusters),
         match = mapply(function(r, m) r %in% MATCH[[m]], representation, mechanism),
         representation = relevel(factor(representation), "unitigs"), model = relevel(factor(model), "lightgbm"))
gap_out <- list()
for (subset in c("full", "noMtb")) {
  g <- if (subset == "noMtb") filter(g0, species != MTB) else g0
  m2 <- lmer(gap ~ match * model + imb + log_n + (1 | species) + (1 | cohort), data = g)
  a <- anova(m2)
  e2 <- as.data.frame(summary(contrast(emmeans(m2, ~ match | model), "revpairwise"), infer = TRUE))
  e2$subset <- subset; e2$n_cells <- nrow(g); e2$n_cohorts <- n_distinct(g$cohort)
  e2$F_match_model <- a["match:model", "F value"]; e2$p_match_model <- a["match:model", "Pr(>F)"]
  cat("\n==== (2) gap ~ match * model:", subset, "====\n")
  print(e2[, c("model", "contrast", "estimate", "lower.CL", "upper.CL", "p.value")], digits = 3)
  gap_out[[subset]] <- e2
}
write.table(bind_rows(gap_out), file.path(OUT, "RR1_03_gap_match_contrast.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# ---- (5) Fig. 4c ------------------------------------------------------------------------------------------------
kk <- read.delim(file.path(W, "tables/C_kover_marker_known.tsv")) |> filter(!is.na(top), top != "", cv == "lineage_aware") |>
  mutate(known = category == "known determinant", cohort = paste(species, antibiotic),
         match = as.character(match) %in% c("True", "TRUE"))
# cross-check: the table's match column against the MATCH definition (rows with a mechanism label)
chk <- kk |> filter(!is.na(mechanism), mechanism != "") |>
  mutate(match_def = mapply(function(r, m) r %in% MATCH[[m]], rep, mechanism))
cat("\nmatch column vs definition, disagreements:", sum(chk$match != chk$match_def), "of", nrow(chk), "\n")

fits <- list(
  list(label = "full", analysis = "main (as published)", d = kk),
  list(label = "noMtb", analysis = "main, M. tuberculosis removed", d = filter(kk, species != MTB)),
  list(label = "acq_mut", analysis = "POST-HOC SENSITIVITY: acquired and mutational cohorts only", d = filter(kk, mechanism %in% c("acquired", "mutational"))),
  list(label = "acq_mut_noMtb", analysis = "POST-HOC SENSITIVITY: acquired and mutational cohorts only, M. tuberculosis removed",
       d = filter(kk, mechanism %in% c("acquired", "mutational"), species != MTB)))
k_out <- lapply(fits, function(f) {
  d5 <- f$d
  m5 <- glmer(known ~ match + rep + (1 | species) + (1 | cohort), family = binomial, data = d5,
              control = glmerControl(optimizer = "bobyqa"))
  co <- summary(m5)$coefficients["matchTRUE", ]
  data.frame(subset = f$label, analysis = f$analysis,
             n_folds_matched = sum(d5$match), n_folds_mismatched = sum(!d5$match),
             known_matched = sum(d5$known[d5$match]), known_mismatched = sum(d5$known[!d5$match]),
             marginal_share_matched = mean(d5$known[d5$match]), marginal_share_mismatched = mean(d5$known[!d5$match]),
             n_cohorts = n_distinct(d5$cohort), n_species = n_distinct(d5$species),
             adjusted_OR = exp(co[1]), adjusted_OR_lo95 = exp(co[1] - 1.96 * co[2]), adjusted_OR_hi95 = exp(co[1] + 1.96 * co[2]),
             adjusted_p = co[4], singular = isSingular(m5),
             converged_warning = paste(m5@optinfo$conv$lme4$messages, collapse = "; "))
})
k_out <- do.call(rbind, k_out)
cat("\n==== (5) Fig. 4c: marginal shares and cohort-adjusted odds ratio (match + rep + species + cohort) ====\n")
print(k_out, digits = 3, row.names = FALSE)
write.table(k_out, file.path(OUT, "RR1_03_fig4c_known_determinant.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# split of the mismatched folds by mechanism (descriptive)
split <- kk |> filter(!is.na(mechanism), mechanism != "") |> group_by(match, mechanism) |>
  summarise(folds = n(), share = mean(known), known = sum(known), .groups = "drop")
print(as.data.frame(split), digits = 3)
write.table(split, file.path(OUT, "RR1_03_fig4c_split_by_mechanism.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
