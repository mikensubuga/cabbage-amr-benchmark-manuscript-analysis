# E3: what drives very major errors? Cohort-level binomial GLMM on VME counts
# (resistant isolates called susceptible / resistant isolates), LightGBM-unitigs,
# with an observation-level random effect (cohort) for overdispersion.
suppressPackageStartupMessages({library(dplyr); library(lme4); library(emmeans)})
e <- read.delim("tables/E_error_rates_default.tsv") |>
  filter(config == "LightGBM unitigs") |>
  mutate(cohort = paste(species, antibiotic), log2_nR = log2(n_R), pctR10 = pct_R / 10,
         mechanism = relevel(factor(mechanism), "acquired"))
res <- list()
for (cv in c("random", "lineage_aware")) {
  d <- filter(e, cv_strategy == cv)
  m <- glmer(cbind(n_vme, n_R - n_vme) ~ log2_nR + pctR10 + mechanism + (1 | species) + (1 | cohort),
             family = binomial, data = d, control = glmerControl(optimizer = "bobyqa"))
  co <- summary(m)$coefficients
  ci <- confint(m, parm = rownames(co), method = "Wald")
  r <- data.frame(cv_strategy = cv, term = rownames(co), OR = exp(co[, 1]), lo = exp(ci[, 1]), hi = exp(ci[, 2]), p = co[, 4])
  print(r, digits = 3, row.names = FALSE); res[[cv]] <- r
}
write.table(bind_rows(res), "tables/E_vme_drivers_glmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
