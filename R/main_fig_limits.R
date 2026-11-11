# Main Fig 7 (consolidated 2026-10-22): what limits prediction on unseen strains = old Fig 8 + old Fig 6c.
# (a) attribution of missed resistant isolates                     <- R/panels_limits.R pa
# (b) learning curves for five cohorts (four patterns + S. pneumoniae penicillin, the largest strain-diversity effect);
#     all 12 cohorts and their summaries are in Supp Fig 10        <- R/panels_limits.R pb, redrawn for five cohorts
# (c) VME vs number of resistant isolates (old 6c)                 <- R/panels_clinical.R pcx
# (d) predicted probability by isolate group                       <- R/panels_limits.R pc
# (e) strain concentration of missed isolates                      <- R/panels_limits.R pd
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr)})
source("R/theme_cabbage.R"); source("R/_panels.R")
e8 <- get_panels("R/panels_limits.R"); e6 <- get_panels("R/panels_clinical.R")
pick <- tibble::tribble(~species, ~antibiotic,
  "Mycobacterium_tuberculosis", "rifampicin", "Klebsiella_pneumoniae", "ceftazidime",
  "Streptococcus_pneumoniae", "penicillin", "Mycobacterium_tuberculosis", "moxifloxacin",
  "Mycobacterium_tuberculosis", "linezolid")
L <- read.delim("tables/LC_all_results.tsv") |> filter(two_class %in% c(TRUE, "True")) |> inner_join(pick, by = c("species", "antibiotic"))
full <- L |> filter(scheme == "full")
L2 <- bind_rows(L |> filter(scheme != "full"), full |> mutate(scheme = "isolates"), full |> mutate(scheme = "lineages")) |>
  group_by(species, antibiotic, scheme, frac) |> summarise(n = mean(n_train), m = mean(f1_macro), .groups = "drop") |>
  mutate(title = factor(paste0("italic('", species_labels[species], "')~", antibiotic),
                        unique(paste0("italic('", species_labels[pick$species], "')~", pick$antibiotic))),
         scheme = factor(scheme, c("isolates", "lineages"), c("Strain diversity kept", "Strain diversity reduced")))
pb <- e8$pb %+% L2 + facet_wrap(~title, nrow = 1, scales = "free_x", labeller = label_parsed) +
  scale_x_log10(breaks = c(300, 1000, 3000), labels = scales::comma) + theme(strip.text = element_text(size = 5.6))
pa <- e8$pa; pc <- e6$pcx; pd <- e8$pc; pe <- e8$pd
fig <- free(pa) / free(pb) / free(pc) / ((pd | pe) + plot_layout(widths = c(1.3, 0.8))) +
  plot_layout(heights = c(1, 0.85, 0.7, 1.05)) + plot_annotation(tag_levels = "a")
save_figure(fig, list(a = pa, b = pb, c = pc, d = pd, e = pe), "build/main_limits", "Fig_limits", width = 180, height = 247,
            panel_sizes = list(a = c(180, 70), b = c(180, 55), c = c(180, 50), d = c(110, 75), e = c(70, 75)))
cat("saved\n")
