# Mixed model for 'where resistance is missed': very major error ~ strain-atypical * borderline MIC + (1 | species) + (1 | cohort)
# Resistant isolates with an MIC, LightGBM-unitigs, random CV.  Output: tables/W_vme_glmm.tsv
suppressPackageStartupMessages({library(arrow); library(dplyr); library(lme4)})
d <- read_parquet("data/derived/W_resistant_isolates.parquet") |> filter(!is.na(k)) |>
  mutate(cohort = paste(species, antibiotic))
fit <- function(f) { m <- glmer(f, data = d, family = binomial, nAGQ = 0)
  s <- summary(m)$coefficients; ci <- confint(m, method = "Wald", parm = "beta_")
  tibble(model = deparse(f), term = rownames(s), OR = exp(s[, 1]), lo = exp(ci[, 1]), hi = exp(ci[, 2]), p = s[, 4]) }
out <- bind_rows(fit(vme ~ atyp + border + (1 | species) + (1 | cohort)), fit(vme ~ atyp * border + (1 | species) + (1 | cohort)))
write.table(out, "tables/W_vme_glmm.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(out, width = 200)
