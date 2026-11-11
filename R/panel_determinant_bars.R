# Panel: which known determinants Kover selected (strain-grouped CV), stacked by representation.
# Counts cohort-representation combinations in which the determinant was the top-ranked rule in >= 3 of 5 folds;
# determinants shown if recovered at least `min_n` times. Used by the Fig 4 test layouts and the supplementary sample.
make_det_bars <- function(min_n = 3, compact = FALSE, vertical = FALSE) {
  rep_order <- c("gene_pa", "gene_cn", "unitigs", "variants")
  rep_lab <- c(gene_pa = "Gene P/A", gene_cn = "Gene copy no.", unitigs = "Unitigs", variants = "Short variants")
  k <- read.delim("tables/C_kover_marker_known.tsv") |> filter(cv == "lineage_aware", category == "known determinant")
  idn <- read.delim("tables/C_kover_marker_identity.tsv") |> select(species, rep, top = feature, names_orig = names)
  k <- k |> left_join(idn, by = c("species", "rep", "top"))
  chrom <- "^(gyr|par|rpo|kat|inh|fab|emb|pnc|rps|rrs|rrl|pbp|pen|mtr|fol|eth|gid|eis|tly|ddn|fbi|rpl|ahp|Rv0678|mmpR)"
  pick_name <- function(amr, nm) {
    if (!is.na(amr) && amr != "") return(sub("\\|.*", "", strsplit(amr, ";")[[1]][1]))
    n <- strsplit(ifelse(is.na(nm), "", nm), ";")[[1]]; c(n[grepl(chrom, n, ignore.case = TRUE)], n)[1]
  }
  family <- function(x) {
    x <- gsub("_", "-", x)
    if (grepl("^bla", x)) return(sub("^(bla[A-Z]+(-M)?).*", "\\1", x))
    if (grepl("^mec[A-Z]", x)) return(sub("^(mec[A-Z]).*", "\\1", x))
    if (grepl(chrom, x, ignore.case = TRUE)) return(sub("^(...)(.)", "\\1\\U\\2", tolower(x), perl = TRUE))
    x
  }
  k <- k |> rowwise() |> mutate(det = family(pick_name(amr, names_orig))) |> ungroup() |>
    mutate(type = case_when(grepl(chrom, det, ignore.case = TRUE) ~ "Chromosomal targets",
                            grepl("^bla", det) ~ "β-lactamases",
                            grepl("^(aac|aph|ant|aad|arm|rmt)", det) ~ "Aminoglycoside enzymes",
                            grepl("^(sul|dfr)", det) ~ "Folate pathway",
                            grepl("^tet", det) ~ "Tetracycline",
                            grepl("^(erm|mef|msr|mph|lnu|vga)", det) ~ "Macrolide/lincosamide",
                            TRUE ~ "Other acquired"))
  maj <- k |> count(species, antibiotic, rep, type, det, name = "folds") |> filter(folds >= 3)
  topdet <- maj |> count(type, det, name = "tot") |> filter(tot >= min_n)
  d <- maj |> filter(det %in% topdet$det) |> count(type, det, rep) |>
    mutate(rep = factor(rep, rep_order), det = factor(det, topdet$det[order(topdet$type, topdet$tot)]))
  xlab <- if (compact) "Cohorts in which the determinant was\nKover's top rule (≥ 3 of 5 folds)" else
    sprintf("Cohort–representation combinations in which the determinant was Kover's top-ranked rule\nin at least 3 of 5 strain-grouped folds (%d of %d named determinants; shown if recovered at least %d times)",
            nrow(topdet), n_distinct(maj$det), min_n)
  if (vertical) {   # full-width row: columns grouped by determinant type, left to right
    short <- c("Aminoglycoside enzymes" = "Aminoglycoside\nenzymes", "Chromosomal targets" = "Chromosomal\ntargets", "Folate pathway" = "Folate\npathway",
               "Macrolide/lincosamide" = "Macrolide/\nlincosamide", "Other acquired" = "Other\nacquired", "Tetracycline" = "Tetracycline", "β-lactamases" = "β-lactamases")
    d <- d |> mutate(det = factor(det, topdet$det[order(topdet$type, -topdet$tot)]), type_short = unname(short[as.character(type)]))
    order_types <- c("Chromosomal targets", "β-lactamases", "Aminoglycoside enzymes", "Macrolide/lincosamide",
                     "Tetracycline", "Other acquired", "Folate pathway")   # narrow single-bar group last, so its label has room
    lev <- unname(short[intersect(order_types, unique(as.character(d$type)))])
    d <- d |> mutate(type_short = factor(type_short, lev))
    shade <- data.frame(type_short = factor(lev[seq_along(lev) %% 2 == 0], lev))   # every other group shaded
    return(ggplot(d, aes(det, n, fill = rep)) +
      geom_rect(data = shade, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey94") +
      geom_col(width = 0.72, colour = "grey45", linewidth = 0.15) +
      facet_grid(. ~ type_short, scales = "free_x", space = "free_x") +
      scale_fill_manual(values = pal_rep, labels = rep_lab, name = NULL) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.05)), breaks = function(l) seq(0, ceiling(l[2] / 5) * 5, 5)) +
      labs(x = NULL, y = "Cohorts in which the determinant was\nKover's top rule (≥ 3 of 5 folds)") +
      theme_cabbage() + theme(axis.text.x = element_text(face = "italic", angle = 50, hjust = 1, size = 5.5),
                              strip.text.x = element_text(size = 5, face = "bold", lineheight = 0.9), strip.clip = "off",
                              panel.spacing.x = unit(0, "mm"),
                              panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
                              legend.position = "right", legend.key.size = unit(3, "mm")))
  }
  ggplot(d, aes(n, det, fill = rep)) +
    geom_col(width = 0.72, colour = "grey45", linewidth = 0.15) +
    facet_grid(type ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(if (compact) 12 else 16), switch = if (compact) "y" else NULL) +
    scale_fill_manual(values = pal_rep, labels = rep_lab, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05)), breaks = function(l) seq(0, ceiling(l[2] / 5) * 5, 5)) +
    labs(x = xlab, y = NULL) +
    theme_cabbage() + theme(axis.text.y = element_text(face = "italic", size = if (compact) 5.5 else 6),
                            strip.text.y = element_text(angle = 0, hjust = 0, size = if (compact) 5.5 else 6),
                            strip.text.y.left = element_text(angle = 0, hjust = 1, size = 5.5), strip.placement = "outside",
                            panel.spacing.y = unit(if (compact) 0.8 else 2, "mm"),
                            panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), legend.position = "bottom")
}
