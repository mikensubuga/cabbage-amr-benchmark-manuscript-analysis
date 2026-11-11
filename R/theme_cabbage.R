# Shared theme + palettes for CABBAGE manuscript figures.
suppressPackageStartupMessages({library(ggplot2); library(wesanderson)})

# Mechanism: validated (CVD-safe, dataviz validator) wesanderson picks.
# #DD8D29 is < 3:1 contrast on white -> always pair with direct/facet labels.
pal_mech <- c(acquired = "#046C9A",   # Zissou1 blue
              mixed = "#DD8D29",      # FantasticFox1 orange
              mutational = "#B40F20") # Moonrise3 / Royal1 red

# One colour = one meaning across all figures (all wesanderson; CVD separation checked with colorspace).
# Methods: LightGBM (the reference configuration) teal vs the ResFinder catalogue orange-red.
col_lgbm <- "#0A9F9D"        # AsteroidCity1
col_catalogue <- "#E54E21"   # AsteroidCity1
# Model families, used wherever models are compared (LightGBM keeps the teal above).
pal_model <- c(lightgbm = "#0A9F9D", kover = "#6C8645", random_forest = "#CEB175", sgd_log_loss = "#79402E")  # AsteroidCity1 + IsleofDogs1
# Lineage / evaluation scheme: purple (strain-grouped CV, strain-atypical isolates); light tint for secondary groups.
col_lineage <- "#35274A"     # Rushmore1
col_lineage_light <- "#9986A5"  # IsleofDogs1
# Resistance prevalence (% resistant): sequential gradient through wesanderson colours, cream -> maroon
grad_prev <- c("#FAEFD1", "#F1BB7B", "#D67236", "#5B1A18")  # Royal1 cream, GrandBudapest1
# Neutrals: reference / background series
col_neutral_dark <- "grey25"; col_neutral_light <- "grey75"
# Data tier (Fig 2a): PATRIC baseline light grey, CABBAGE-enriched dark grey (no extra hue on an already busy figure)
col_data <- col_neutral_dark

# Species (only where species is a colour dimension, e.g. Fig 3a); wesanderson, none reuses a colour with another meaning.
pal_species <- c(Escherichia_coli = "#5785C1", Klebsiella_pneumoniae = "#F2AD00", Salmonella_enterica = "#175149",
                 Staphylococcus_aureus = "#F8AFA8", Streptococcus_pneumoniae = "#8D8680", Neisseria_gonorrhoeae = "#972D15",
                 Mycobacterium_tuberculosis = "#CB7A5C")  # AsteroidCity3, Darjeeling1, AsteroidCity2, Royal2, IsleofDogs1, Cavalcanti1

# Representation (only where representation itself is the colour): wesanderson Darjeeling1 without its orange
# (best colour-blind separation of the 4-colour subsets). User's current choice, 2026-10-14; may be revisited.
pal_rep <- c(gene_pa = "#F2AD00", gene_cn = "#FF0000", unitigs = "#5BBCD6", variants = "#00A08A")

species_labels <- c(
  Escherichia_coli = "E. coli", Klebsiella_pneumoniae = "K. pneumoniae",
  Salmonella_enterica = "S. enterica", Staphylococcus_aureus = "S. aureus",
  Streptococcus_pneumoniae = "S. pneumoniae", Neisseria_gonorrhoeae = "N. gonorrhoeae",
  Mycobacterium_tuberculosis = "M. tuberculosis")
cv_labels <- c(random = "Random CV", lineage_aware = "Strain-grouped CV")

# Nature Communications figure rules: Helvetica/Arial, 5-7 pt text, lowercase bold panel letters (8 pt),
# width <= 183 mm (we use 180), height <= ~240 mm, vector PDF plus 600-dpi PNG for combination artwork.
FIG_FAMILY <- "Helvetica"
ggplot2::update_geom_defaults("text", list(family = FIG_FAMILY))
ggplot2::update_geom_defaults("label", list(family = FIG_FAMILY))

theme_cabbage <- function(base_size = 7) {
  theme_minimal(base_size = base_size, base_family = FIG_FAMILY) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
          strip.text = element_text(face = "bold", hjust = 0),
          axis.title = element_text(colour = "grey20"),
          axis.text = element_text(colour = "grey30"),
          legend.position = "bottom", legend.title = element_blank(),
          plot.tag = element_text(face = "bold", size = 8),
          plot.background = element_rect(fill = "white", colour = NA))
}

# Save an assembled figure as <dir>/<name>.png|.svg|.pdf and export the data of each panel in `panels` (named by its
# letter) for the Source Data file. panel_sizes is accepted and ignored.
# Journal style: no titles or subtitles on figures; panels carry only their letter (a, b, ...). The text that used to
# sit in subtitles lives in manuscript/figure_legends.md. Set options(cabbage.keep_titles = TRUE) for working drafts.
strip_titles <- function(p) {
  if (isTRUE(getOption("cabbage.keep_titles"))) return(p)
  th <- theme(plot.title = element_blank(), plot.subtitle = element_blank())
  if (inherits(p, "patchwork")) p & th else p + th
}

# Vector PDF for submission. grDevices::cairo_pdf cannot load on this machine (no X11 libraries), so the SVG is
# converted with rsvg-convert, which keeps vector paths and Unicode symbols.
svg_to_pdf <- function(svg) {
  rsvg <- Sys.which("rsvg-convert")
  if (!nzchar(rsvg)) rsvg <- path.expand("~/opt/miniconda3/bin/rsvg-convert")
  if (file.exists(rsvg)) system2(rsvg, c("-f", "pdf", "-o", shQuote(sub("\\.svg$", ".pdf", svg)), shQuote(svg)))
  else warning("rsvg-convert not found; no PDF written for ", svg)
}

save_figure <- function(fig, panels, dir, name, width, height, panel_sizes = list(), allow_dropped = FALSE) {
  # Guard: ggplot silently drops points outside axis limits ("Removed n rows ... outside the scale range").
  # Render once into a null device and stop if that happens, unless allow_dropped = TRUE is passed deliberately.
  if (!allow_dropped) {
    dropped <- character()
    withCallingHandlers({ grDevices::pdf(NULL); print(fig); grDevices::dev.off() },
      warning = function(w) if (grepl("Removed [0-9]+ rows", conditionMessage(w))) {
        dropped <<- c(dropped, conditionMessage(w)); invokeRestart("muffleWarning") })
    if (length(dropped)) stop(sprintf("%s: ggplot dropped data (%s). Fix axis limits or pass allow_dropped = TRUE.",
                                      name, paste(unique(dropped), collapse = " | ")))
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  export_source_data(fig, panels, name)
  fig <- strip_titles(fig)
  panels <- lapply(panels, strip_titles)
  if (height > 247) warning(sprintf("%s is %d mm tall; Nature-family pages allow about 247 mm", name, height))
  ggsave(file.path(dir, paste0(name, ".png")), fig, width = width, height = height, units = "mm", dpi = 600,
         bg = "white", device = ragg::agg_png)
  svg <- file.path(dir, paste0(name, ".svg"))
  ggsave(svg, fig, width = width, height = height, units = "mm", device = svglite::svglite)
  svg_to_pdf(svg)
  invisible(NULL)
}

# ---- Source Data -------------------------------------------------------------------------------------------------
# For each panel, write the data of every plotted layer to build/source_data/<name>/<panel>__<k>__<geom>.tsv, keeping the
# columns the plot maps (aesthetics and facets). scripts/64_source_data.py assembles them into one workbook.
# Called by save_figure(); a figure saved without panels is exported as a single panel.
source_data_frames <- function(p) {
  if (inherits(p, "patchwork")) {
    subs <- p$patches$plots
    base <- p; class(base) <- setdiff(class(base), "patchwork"); base$patches <- NULL
    return(c(source_data_frames(base), unlist(lapply(subs, source_data_frames), recursive = FALSE)))
  }
  if (!inherits(p, "ggplot")) return(list())
  vars_of <- function(m) unique(unlist(lapply(m, function(q) {
    e <- if (rlang::is_quosure(q)) rlang::quo_get_expr(q) else q
    if (is.language(e)) all.vars(e) else character()
  })))
  facet_vars <- tryCatch(unique(c(names(p$facet$params$facets), names(p$facet$params$rows), names(p$facet$params$cols))),
                         error = function(e) character())
  out <- list()
  for (l in p$layers) tryCatch({
    d <- l$layer_data(p$data)
    if (is.data.frame(d) && nrow(d) > 0) {
    ids <- c("species", "antibiotic", "drug", "cohort", "sample_id", "feature")  # identify each row even if unmapped
    keep <- intersect(c(ids, facet_vars, vars_of(if (isTRUE(l$inherit.aes)) c(p$mapping, l$mapping) else l$mapping),
                        names(l$aes_params)), names(d))
    keep <- keep[vapply(d[keep], is.atomic, logical(1))]
    deco <- c("xmin", "xmax", "ymin", "ymax", "xintercept", "yintercept")  # background bands and reference lines
    if (length(keep) && !all(keep %in% deco))
      out[[length(out) + 1]] <- list(geom = sub("^Geom", "", class(l$geom)[1]), data = unique(as.data.frame(d)[, keep, drop = FALSE]))
    }
  }, error = function(e) warning("source data: skipped a ", class(l$geom)[1], " layer: ", conditionMessage(e)))
  out
}
export_source_data <- function(fig, panels, name) {
  dir <- file.path("build/source_data", name)
  unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!length(panels)) panels <- list(fig)
  if (is.null(names(panels))) names(panels) <- ""
  for (i in seq_along(panels)) {
    tag <- names(panels)[i]
    frames <- source_data_frames(panels[[i]])
    seen <- list()
    for (k in seq_along(frames)) {
      d <- frames[[k]]$data
      if (any(vapply(seen, identical, logical(1), d))) next
      seen[[length(seen) + 1]] <- d
      d[] <- lapply(d, function(v) if (is.factor(v) || is.character(v)) gsub("[\r\n\t]+", " ", as.character(v)) else v)
      write.table(d, file.path(dir, sprintf("%s__%02d__%s.tsv", tag, k, frames[[k]]$geom)), sep = "\t", row.names = FALSE,
                  quote = FALSE, na = "")
    }
  }
}
