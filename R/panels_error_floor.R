# Panel source for Fig. 6 (R/main_fig_clinical_breakpoint.R).
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# Fig 7: residual errors concentrate at the breakpoint (random CV throughout). Merged 2026-10-19 from the old Fig 7 and the
# breakpoint-robustness supplementary figure (old scripts kept as R/archive_*_pre_2026-10-19.R).
# (a) errors by MIC position for all 16 ML configurations, LightGBM (unitigs) and ResFinder (covered cohorts only)
# (b) LightGBM errors by MIC position scored against four labels, on the common set of isolates with all four labels
# (c) within-cohort odds ratios of persistent error near the breakpoint across data subsets, databases and species
# (d) persistent errors when CLSI and EUCAST interpretations of the same MIC agree or disagree (no M. tuberculosis)
# (e) drug-level resistance determinants (scripts/drug_determinants.py; intrinsic elements removed; stricter than the class-level matching of Fig 4e) by MIC position (no M. tuberculosis)
# Old 7b and old S5c are in R/figS_breakpoint_extra.R; old 7d (removing borderline isolates from evaluation) is text only.
suppressPackageStartupMessages({library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/theme_cabbage.R")
sp_order <- c("Escherichia_coli", "Klebsiella_pneumoniae", "Salmonella_enterica", "Staphylococcus_aureus",
              "Streptococcus_pneumoniae", "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis")
pos_lab <- function(k) ifelse(k == 0, "0\nS", ifelse(k == 1, "+1\nR", ifelse(k > 0, paste0("+", k), as.character(k))))
band <- annotate("rect", xmin = -0.5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey92")
grid_y <- theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3), panel.grid.major.x = element_blank())
ital <- function(x) {                       # italic species names, plain text otherwise
  out <- lapply(x, function(s) if (s %in% species_labels) bquote(italic(.(s))) else s)
  do.call(expression, out)
}

# ---- (a) errors by MIC position, three methods ------------------------------------------------
pal_meth <- c("All 16 ML configurations wrong" = "grey15", "LightGBM (unitigs) wrong" = col_lgbm, "ResFinder wrong" = col_catalogue)
t <- read.delim("tables/F_error_by_bp_distance.tsv") |>
  select(k, `All 16 ML configurations wrong` = consensus, `LightGBM (unitigs) wrong` = lgbm, `ResFinder wrong` = resfinder) |>
  pivot_longer(-k, names_to = "what", values_to = "rate") |> mutate(what = factor(what, names(pal_meth)))
pa <- ggplot(t, aes(k, rate, colour = what)) + band +
  geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
  annotate("text", x = -2.6, y = 0.335, label = "labelled\nsusceptible", size = 2, colour = "grey35", lineheight = 0.9) +
  annotate("text", x = 3.8, y = 0.335, label = "labelled\nresistant", size = 2, colour = "grey35", lineheight = 0.9) +
  scale_colour_manual(values = pal_meth, name = NULL) +
  scale_x_continuous(breaks = -5:6, labels = c("≤−5", -4:-1, "0\nS", "+1\nR", paste0("+", 2:5), "≥+6")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.36)) +
  guides(colour = guide_legend(ncol = 1)) +
  labs(x = "MIC position (doubling dilutions from the breakpoint)", y = "Isolates misclassified") +
  theme_cabbage() + grid_y + theme(legend.position = "bottom", legend.key.height = unit(3, "mm"))

# ---- (b) LightGBM errors scored against four labels (common set) ------------------------------
pal4 <- c("Benchmark label, data-derived breakpoint" = "#29211F", "Source-reported phenotype" = "#798E87",
          "CLSI 2025 re-interpretation" = "#C27D38", "EUCAST 2025 re-interpretation" = "#CCC591")
ro <- read.delim("tables/F_robust_anchor_or.tsv")
an <- read.delim("tables/F_robust_anchor_profiles.tsv") |> mutate(anchor = factor(anchor, names(pal4)))
pb <- ggplot(an, aes(k, lgbm_error, colour = anchor)) + band +
  geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
  scale_colour_manual(values = pal4, name = "Scored against", labels = c("Benchmark label", "Phenotype reported by the source",
                                                                          "CLSI 2025 re-interpretation", "EUCAST 2025 re-interpretation")) +
  scale_x_continuous(breaks = -4:5, labels = pos_lab) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.36)) +
  guides(colour = guide_legend(ncol = 1, title.position = "top")) +
  labs(x = "MIC position", y = "LightGBM (unitigs) errors",
       subtitle = sprintf("Isolates with all four labels: %s pairs, %d cohorts", scales::comma(ro$common_set_pairs[1]), ro$common_set_cohorts[1])) +
  theme_cabbage() + grid_y + theme(legend.position = "bottom", legend.key.height = unit(3, "mm"),
                                   legend.title = element_text(size = 6, face = "bold"))

# ---- (c) odds ratios across subsets, databases and species ------------------------------------
pal_grp <- c("Data subsets" = "#273046", "By source database" = "#9A8822", "By species" = "#899DA4")  # BottleRocket2, Royal2, Royal1
db_lab <- c(PATRIC = "PATRIC", NCBI_antibiogram = "NCBI antibiogram", CABBAGE_PubMed_data = "Literature (CABBAGE)",
            NARMS = "NARMS", COMPARE_ML = "COMPARE-ML", pathogenwatch = "Pathogenwatch")
sub_lab <- c(all = "All isolates with an MIC", "broth dilution only" = "Broth dilution only", "uncensored MIC only" = "Uncensored MIC only",
             "single record only" = "Single record only", "broth + uncensored + single" = "All three restrictions")
st <- read.delim("tables/F_stats_tests.tsv") |> filter(outcome == "persistent error", stratum != "replicates straddle breakpoint") |>
  transmute(stratum, or = mh_or, lo = boot_lo, hi = boot_hi,
            group = case_when(grepl("^species", stratum) ~ "By species", grepl("^database", stratum) ~ "By source database", TRUE ~ "Data subsets")) |>
  mutate(stratum = sub("^(species|database): ", "", stratum),
         stratum = case_when(stratum %in% names(db_lab) ~ db_lab[stratum], stratum %in% names(sub_lab) ~ sub_lab[stratum],
                             stratum %in% names(species_labels) ~ species_labels[stratum], TRUE ~ stratum))
gl <- read.delim("tables/F_robust_glmm.tsv") |> filter(outcome == "consensus_error", term == "nearTRUE")
st <- bind_rows(st, tibble(stratum = "Adjusted mixed model", or = gl$OR, lo = gl$lo, hi = gl$hi, group = "Data subsets")) |>
  mutate(stratum = factor(stratum, rev(unique(stratum))), group = factor(group, names(pal_grp)))
pc <- ggplot(st, aes(or, stratum, colour = group)) +
  geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5, na.rm = TRUE) +
  geom_point(size = 1.7) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = pal_grp, guide = "none") +
  scale_y_discrete(labels = ital) +
  scale_x_log10(breaks = c(0.3, 1, 3, 10, 30, 100), labels = c("0.3", "1", "3", "10", "30", "100")) +
  labs(x = "Odds ratio of persistent error within one dilution\nof the breakpoint (within cohorts, log scale)", y = NULL) +
  theme_cabbage() + theme(strip.text.y = element_text(angle = 0, face = "bold", size = 6, hjust = 0), strip.background = element_blank(),
                          axis.text.y = element_text(size = 6), strip.clip = "off")

# ---- (d) CLSI vs EUCAST disagreement -------------------------------------------------------------
ce <- read_parquet("data/derived/isolate_error_floor.parquet") |> filter(!is.na(Updated_phenotype_CLSI), !is.na(Updated_phenotype_EUCAST)) |>
  mutate(across(c(Updated_phenotype_CLSI, Updated_phenotype_EUCAST), ~ tolower(trimws(.x)))) |>
  filter(Updated_phenotype_CLSI %in% c("resistant", "susceptible", "intermediate"),
         Updated_phenotype_EUCAST %in% c("resistant", "susceptible", "intermediate")) |>
  mutate(disc = ifelse(Updated_phenotype_CLSI != Updated_phenotype_EUCAST, "Disagree", "Agree"))
cc <- ce |> group_by(species, disc) |> summarise(rate = mean(consensus_error), n = n(), .groups = "drop") |>
  bind_rows(ce |> group_by(disc) |> summarise(rate = mean(consensus_error), n = n()) |> mutate(species = "All species")) |>
  filter(n >= 30) |> mutate(sp = factor(species, rev(c("All species", sp_order))))
pd <- ggplot(cc, aes(rate, sp)) +
  geom_line(aes(group = sp), colour = "grey75", linewidth = 0.5) +
  geom_point(aes(fill = disc), shape = 21, size = 2, colour = "grey15") +
  geom_text(data = function(x) filter(x, disc == "Disagree"), aes(label = sprintf("%.1f%%", 100 * rate)),
            nudge_y = 0.36, size = 1.9, colour = "grey20") +
  scale_fill_manual(values = c(Agree = "white", Disagree = "#5B1A18"), name = "CLSI and EUCAST\ninterpretations") +
  scale_y_discrete(labels = function(x) ital(ifelse(x %in% names(species_labels), species_labels[x], x))) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0.03, 0.12))) +
  labs(x = "Isolates misclassified by all\n16 ML configurations", y = NULL) +
  theme_cabbage() + theme(legend.position = "bottom", legend.title = element_text(size = 6, face = "bold"),
                          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))

# ---- (e) drug-level determinants (intrinsic removed), composition by MIC position ---------------
pal_det <- c("No determinant" = "#D3DDDC", "One determinant" = "#81A88D", "Two or more" = "#02401B")  # Chevalier1, Cavalcanti1
bg <- read_parquet("data/derived/breakpoint_genotypes.parquet") |> mutate(k = pmin(pmax(k, -3), 5))
de <- bg |> group_by(k) |> summarise(n = n(), `No determinant` = mean(n_det == 0), `One determinant` = mean(n_det == 1),
                                      `Two or more` = mean(n_det >= 2), .groups = "drop") |>
  pivot_longer(names(pal_det), names_to = "cat", values_to = "share") |> mutate(cat = factor(cat, rev(names(pal_det))))
pe <- ggplot(de, aes(k, share, fill = cat)) + band +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal_det, breaks = names(pal_det), name = NULL) +
  scale_x_continuous(breaks = -3:5, labels = pos_lab) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  labs(x = "MIC position", y = "Isolates by number of known\nresistance determinants for the drug") +
  theme_cabbage() + grid_y + theme(legend.position = "bottom", legend.key.size = unit(3, "mm"))
