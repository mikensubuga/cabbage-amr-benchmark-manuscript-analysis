# Panel source for Fig. 4 (R/main_fig_markers.R).
# The figure scripts read this file up to its end with get_panels() (R/_panels.R); it saves no figure itself.
# SAMPLE (option 2): new figure "Kover and LightGBM arrive at the same markers". Strain-grouped CV throughout.
# (a) top feature is a known determinant of the drug: LightGBM (top SHAP feature) vs Kover (top rule), matched vs mismatched
# (b) SHAP rank of Kover's most frequent top rule within the same LightGBM run (same feature matrices, same feature IDs)
# (c-f) SHAP summary (beeswarm) plots for four flagship cohorts in their matched representation; bold = known determinant,
#       star = also Kover's top rule in at least one fold
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(ggbeeswarm); library(patchwork)})
source("R/theme_cabbage.R")
col_kover <- pal_model[["kover"]]
r <- read.delim("tables/SHAP_vs_kover_runs.tsv") |> filter(cv_strategy == "lineage_aware") |>
  mutate(match = factor(ifelse(match %in% c(TRUE, "True"), "Matched", "Mismatched"), c("Matched", "Mismatched")))
nn <- r |> count(match)

# (a)
a <- r |> group_by(match) |> summarise(`Kover (top rule)` = mean(kover_known_share),
                                       `LightGBM (top SHAP feature)` = mean(shap_top1_known %in% c(TRUE, "True")), .groups = "drop") |>
  pivot_longer(-match, names_to = "model", values_to = "share") |>
  mutate(model = factor(model, c("Kover (top rule)", "LightGBM (top SHAP feature)")))
pa <- ggplot(a, aes(match, share, fill = model)) +
  geom_col(position = position_dodge(0.78), width = 0.72) +
  geom_text(aes(label = scales::percent(share, 1)), position = position_dodge(0.78), vjust = -0.4, size = 2.2) +
  scale_fill_manual(values = c("Kover (top rule)" = col_kover, "LightGBM (top SHAP feature)" = col_lgbm), name = NULL) +
  scale_x_discrete(labels = function(x) paste0(x, "\n(", nn$n[match(x, nn$match)], " runs)")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Representation vs resistance mechanism", y = "Top feature is a known\ndeterminant of the drug") +
  theme_cabbage() + theme(legend.position = "inside", legend.position.inside = c(0.68, 0.88), legend.direction = "vertical",
                          legend.key.size = unit(3, "mm"), legend.background = element_rect(fill = "white", colour = NA),
                          panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

# (b)
lv <- c("1", "2–5", "6–10", "11–20", ">20", "not in top 200")
pal_rank <- setNames(c("#02401B", "#81A88D", "#D3DDDC", "grey85", "grey70", "grey50"), lv)
b <- r |> mutate(bin = as.character(cut(kover_modal_shap_rank, c(0, 1, 5, 10, 20, Inf), labels = lv[1:5])),
                 bin = factor(ifelse(is.na(bin), "not in top 200", bin), rev(lv))) |>
  count(match, bin) |> group_by(match) |> mutate(share = n / sum(n)) |> ungroup()
top5 <- r |> group_by(match) |> summarise(t5 = mean(!is.na(kover_modal_shap_rank) & kover_modal_shap_rank <= 5), .groups = "drop")
pb <- ggplot(b, aes(share, match, fill = bin)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  geom_text(data = top5, aes(x = 1.02, y = match, label = paste0(scales::percent(t5, 1), "\nin top 5")), inherit.aes = FALSE,
            hjust = 0, size = 2, lineheight = 0.9, colour = "grey20") +
  scale_fill_manual(values = pal_rank, breaks = lv, name = "Rank of Kover's top rule among LightGBM SHAP features") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.22), breaks = seq(0, 1, 0.25)) +
  scale_y_discrete(limits = rev) +
  labs(x = "Runs", y = NULL) +
  theme_cabbage() + theme(legend.position = "bottom", legend.key.size = unit(2.6, "mm"), legend.title = element_text(size = 6),
                          legend.text = element_text(size = 5.6), legend.spacing.x = unit(0.5, "mm")) +
  guides(fill = guide_legend(nrow = 1, title.position = "top", reverse = FALSE))

# (c-f) beeswarms
d <- read.delim("tables/SHAP_beeswarm_data.tsv") |>
  mutate(known = known %in% c(TRUE, "True"), kover_top = kover_top %in% c(TRUE, "True")) |>
  group_by(species, antibiotic, feature) |> mutate(v = (value - min(value)) / max(max(value) - min(value), 1e-9)) |> ungroup() |>
  mutate(lab = paste0(ifelse(kover_top, "★ ", ""), label))
rep_lab <- c(gene_cn = "gene copy number", variants = "short variants", unitigs = "unitigs")
bee <- function(sp, ab, note = NULL) {
  x <- filter(d, species == sp, antibiotic == ab)
  lvls <- x |> distinct(rank, lab, known) |> arrange(desc(rank))
  x$lab <- factor(x$lab, lvls$lab)
  ggplot(x, aes(shap, lab)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_quasirandom(aes(colour = v), orientation = "y", width = 0.35, size = 0.3, alpha = 0.8, stroke = 0) +
    scale_colour_gradientn(colours = wes_palette("Zissou1", 5, type = "continuous"), limits = c(0, 1), breaks = c(0, 1),
                           labels = c("low", "high"), name = "Feature value") +
    labs(x = "SHAP value (towards resistant →)", y = NULL,
         subtitle = if (is.null(note)) bquote(italic(.(species_labels[[sp]])) ~ .(paste0(gsub("_", " ", ab), " (", rep_lab[[x$representation[1]]], ")")))
                    else bquote(atop(italic(.(species_labels[[sp]])) ~ .(paste0(gsub("_", " ", ab), " (", rep_lab[[x$representation[1]]], ")")), .(note)))) +
    theme_cabbage() + theme(axis.text.y = element_text(size = 5.4, face = ifelse(lvls$known, "bold", "plain")),
                            plot.subtitle = element_text(size = 6.5), legend.key.height = unit(2, "mm"), legend.key.width = unit(8, "mm"),
                            panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
}
pc <- bee("Klebsiella_pneumoniae", "ceftazidime"); pd <- bee("Mycobacterium_tuberculosis", "rifampicin")
pe <- bee("Neisseria_gonorrhoeae", "ciprofloxacin"); pf <- bee("Streptococcus_pneumoniae", "penicillin")
bees <- (pc | pd) / (pe | pf) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
