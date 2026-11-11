# SHAP section: is LightGBM's top SHAP feature a known determinant more often with a representation that matches the mechanism?
# Binomial mixed model as for Fig 4e (adjusted for representation; random intercepts for species and cohort), per CV scheme.
suppressPackageStartupMessages({library(dplyr); library(lme4)})
r <- read.delim("tables/SHAP_vs_kover_runs.tsv") |> mutate(cohort = paste(species, antibiotic), match = match %in% c(TRUE, "True"),
                                                           known = shap_top1_known %in% c(TRUE, "True"), known5 = shap_known_in_top5 %in% c(TRUE, "True"))
out <- list()
for (cv in c("lineage_aware", "random")) for (y in c("known", "known5")) {
  d <- filter(r, cv_strategy == cv); d$y <- d[[y]]
  fit <- tryCatch(glmer(y ~ match + representation + (1 | species) + (1 | cohort), family = binomial, data = d, nAGQ = 0), error = function(e) NULL)
  ft <- fisher.test(table(d$match, d$y))
  co <- if (!is.null(fit)) summary(fit)$coefficients["matchTRUE", ] else c(NA, NA, NA, NA)
  out[[length(out) + 1]] <- data.frame(cv = cv, outcome = y, runs = nrow(d), matched = mean(d$y[d$match]), mismatched = mean(d$y[!d$match]),
    glmm_OR = exp(co[1]), glmm_lo = exp(co[1] - 1.96 * co[2]), glmm_hi = exp(co[1] + 1.96 * co[2]), glmm_p = co[4],
    fisher_OR = unname(ft$estimate), fisher_lo = ft$conf.int[1], fisher_hi = ft$conf.int[2], fisher_p = ft$p.value)
}
res <- bind_rows(out); write.table(res, "tables/SHAP_glmm.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(res, digits = 3)
