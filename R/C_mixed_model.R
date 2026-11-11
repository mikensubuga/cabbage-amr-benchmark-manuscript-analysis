# Storyline C mixed models.
# (1) matched gap ~ representation * model + mech + log n + |%R-50| + (1|species) + (1|cohort)
# (2) gap ~ match + model: does representation-mechanism mismatch explain lineage fragility?
# (3) accuracy on lineage-discordant isolates (random CV) ~ match * model, binomial GLMM
suppressPackageStartupMessages({library(dplyr); library(lmerTest); library(emmeans); library(lme4)})
MATCH <- list(acquired = c("gene_pa", "gene_cn", "unitigs"), mutational = c("variants", "unitigs"), mixed = "unitigs")
g <- read.delim("tables/C_matched_gaps.tsv") |>
  filter(model %in% c("lightgbm", "random_forest", "sgd_log_loss", "kover")) |>
  mutate(cohort = paste(species, antibiotic), imb = abs(pct_R - 50) / 50, log_n = log10(n_clusters),
         match = mapply(function(r, m) r %in% MATCH[[m]], representation, mechanism),
         representation = relevel(factor(representation), "unitigs"), model = relevel(factor(model), "lightgbm"))
m1 <- lmer(gap ~ representation * model + mechanism + imb + log_n + (1 | species) + (1 | cohort), data = g)
cat("==== (1) gap ~ rep * model ====\n"); print(anova(m1))
write.table(cbind(term = rownames(anova(m1)), as.data.frame(anova(m1))), "tables/C_gap_anova.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
e1 <- as.data.frame(summary(emmeans(m1, ~ representation | model), infer = TRUE))
print(e1[, c("model", "representation", "emmean", "lower.CL", "upper.CL")], digits = 3)
write.table(e1, "tables/C_gap_emmeans_rep_model.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

m2 <- lmer(gap ~ match * model + imb + log_n + (1 | species) + (1 | cohort), data = g)
cat("\n==== (2) gap ~ match * model ====\n"); print(anova(m2))
e2 <- summary(contrast(emmeans(m2, ~ match | model), "revpairwise"), infer = TRUE)
print(as.data.frame(e2)[, c("model", "contrast", "estimate", "lower.CL", "upper.CL", "p.value")], digits = 3)
write.table(as.data.frame(e2), "tables/C_gap_match_contrast.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

dd <- read.delim("tables/C_discordant_accuracy.tsv") |>
  mutate(cohort = paste(species, antibiotic), k = round(acc_discordant * n_discordant),
         model = relevel(factor(model), "lightgbm"))
m3 <- glmer(cbind(k, n_discordant - k) ~ match * model + (1 | species) + (1 | cohort), family = binomial, data = dd,
            control = glmerControl(optimizer = "bobyqa"))
e3 <- summary(emmeans(m3, ~ match | model, type = "response"), infer = TRUE)
cat("\n==== (3) accuracy on lineage-discordant isolates (random CV) ====\n")
print(as.data.frame(e3)[, c("model", "match", "prob", "asymp.LCL", "asymp.UCL")], digits = 3)
c3 <- summary(contrast(emmeans(m3, ~ match | model), "revpairwise", type = "response"), infer = TRUE)
print(as.data.frame(c3)[, c("model", "contrast", "odds.ratio", "asymp.LCL", "asymp.UCL", "p.value")], digits = 3)
write.table(as.data.frame(c3), "tables/C_discordant_or.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(as.data.frame(e3), "tables/C_discordant_emmeans.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# (4) Kover marker consistency (Fig 4d): is the top rule the same in all 5 folds? ~ match + representation, binomial GLMM
ks <- read.delim("tables/C_kover_marker_stability.tsv") |> filter(model == "kover", n_folds == 5) |>
  mutate(match = mapply(function(r, m) r %in% MATCH[[m]], rep, mechanism), stable = n_same == 5, cohort = paste(species, antibiotic))
ks_out <- lapply(c("lineage_aware", "random"), function(cvs) {
  d4 <- filter(ks, cv == cvs)
  m4 <- glmer(stable ~ match + rep + (1 | species) + (1 | cohort), family = binomial, data = d4, control = glmerControl(optimizer = "bobyqa"))
  co <- summary(m4)$coefficients["matchTRUE", ]
  data.frame(cv = cvs, n_cells = nrow(d4), share_matched = mean(d4$stable[d4$match]), share_mismatched = mean(d4$stable[!d4$match]),
             OR = exp(co[1]), lo = exp(co[1] - 1.96 * co[2]), hi = exp(co[1] + 1.96 * co[2]), p = co[4])
})
ks_out <- do.call(rbind, ks_out)
cat("\n==== (4) Kover top-rule consistency, matched vs mismatched ====\n"); print(ks_out, digits = 3)
write.table(ks_out, "tables/C_marker_stability_glmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# (5) Kover marker identity (Fig 4e): is the top rule a known determinant? ~ match + representation, binomial GLMM
kk <- read.delim("tables/C_kover_marker_known.tsv") |> filter(!is.na(top), top != "") |>
  mutate(known = category == "known determinant", cohort = paste(species, antibiotic), match = as.character(match) %in% c("True", "TRUE"))
kk_out <- lapply(c("lineage_aware", "random"), function(cvs) {
  d5 <- filter(kk, cv == cvs)
  m5 <- glmer(known ~ match + rep + (1 | species) + (1 | cohort), family = binomial, data = d5, control = glmerControl(optimizer = "bobyqa"))
  co <- summary(m5)$coefficients["matchTRUE", ]
  data.frame(cv = cvs, n_folds = nrow(d5), n_cohorts = n_distinct(d5$cohort), share_matched = mean(d5$known[d5$match]),
             share_mismatched = mean(d5$known[!d5$match]), OR = exp(co[1]), lo = exp(co[1] - 1.96 * co[2]), hi = exp(co[1] + 1.96 * co[2]), p = co[4])
})
kk_out <- do.call(rbind, kk_out)
cat("\n==== (5) Kover top rule is a known determinant, matched vs mismatched ====\n"); print(kk_out, digits = 3)
write.table(kk_out, "tables/C_marker_identity_glmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
