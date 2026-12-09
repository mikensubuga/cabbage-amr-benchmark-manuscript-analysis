# RR1_07 (mixed model): capped vs other cohorts, linear mixed model outcome ~ capped + (1 | species), REML, Satterthwaite df
# (lmerTest). Capping exists only in E. coli, S. enterica and M. tuberculosis, so the species intercept makes the estimate a
# within-species contrast. Reads review_r1/tables/RR1_07_cohorts.tsv; writes review_r1/tables/RR1_07_capped_lmm.tsv.
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
d <- read.delim("review_r1/tables/RR1_07_cohorts.tsv")
d$capped <- as.integer(d$capped == "True")
d$log10_n_R <- log10(d$n_R)
d$log10_n_bench <- log10(d$n)
specs <- list(c("f1_random", ""), c("f1_strain_grouped", ""), c("loss", ""), c("pct_R", ""), c("log10_n_R", ""),
              # sensitivity: is the loss difference a cohort-size effect? (within these species, uncapped cohorts are the small ones)
              c("loss", " + log10_n_R"), c("loss", " + log10_n_bench"))
out <- do.call(rbind, lapply(specs, function(sp) {
  v <- sp[1]
  m <- lmer(as.formula(paste0(v, " ~ capped", sp[2], " + (1 | species)")), data = d, REML = TRUE)
  s <- coef(summary(m))["capped", ]; ci <- confint(m, parm = "capped", method = "Wald")
  data.frame(outcome = v, adjusted_for = sub("^ \\+ ", "", sp[2]), estimate_capped_minus_other = s[["Estimate"]], ci_low = ci[1], ci_high = ci[2],
             df = s[["df"]], p = s[["Pr(>|t|)"]], singular = isSingular(m), n_cohorts = nrow(d))
}))
write.table(out, "review_r1/tables/RR1_07_capped_lmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(format(out, digits = 3), row.names = FALSE)
