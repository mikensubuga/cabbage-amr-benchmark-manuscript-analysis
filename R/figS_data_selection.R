# Supplementary figure: data selection flow (CONSORT-style). Main steps run down the left; what each step removed is
# shown to the right. Counts are in data/data_selection_steps.tsv (steps 1-6 transcribed from the Methods, where the
# cohort-building step on the server reported them); the final step is checked here against the benchmark data.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("R/theme_cabbage.R")

s <- read.delim("data/data_selection_steps.tsv", stringsAsFactors = FALSE)

# the final box must match the data the analyses use
iso <- arrow::read_parquet("data/derived/isolate_clusters.parquet")
final <- s$detail[s$step == max(s$step) & s$box == "main"]
expect <- sprintf("%d cohorts in %d species; %s labels from %s isolates", nrow(distinct(iso, species, antibiotic)),
                  n_distinct(iso$species), format(nrow(iso), big.mark = ","), format(n_distinct(iso$sample_id), big.mark = ","))
if (final != expect) stop("final box '", final, "' does not match the data: '", expect, "'")

wrap <- function(x, w) vapply(x, function(z) paste(strwrap(z, w), collapse = "\n"), "")
nl <- function(x) lengths(regmatches(x, gregexpr("\n", x))) + 1     # lines in a wrapped label
n <- max(s$step)
H <- 0.78; gap <- 0.42                                  # box height, vertical gap
y_of <- function(k) -(k - 1) * (H + gap)                # top of main box k
m <- s |> filter(box == "main") |>
  mutate(ytop = y_of(step), ybot = ytop - H, ymid = ytop - H / 2, t = wrap(title, 60), d = wrap(detail, 62),
         lt = nl(t), ld = nl(d))
x <- s |> filter(box == "excluded") |>
  mutate(ymid = y_of(step) - H - gap / 2, t = wrap(title, 50), d = wrap(detail, 52), lt = nl(t), ld = nl(d))
LH <- 0.125                                             # height of one text line, in y units
X0 <- 0; X1 <- 4.6; XE0 <- 5.15; XE1 <- 9.3; xc <- (X0 + X1) / 2

p <- ggplot() +
  geom_segment(data = m |> filter(step < n), aes(x = xc, xend = xc, y = ybot, yend = ybot - gap),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"), colour = "grey35", linewidth = 0.35) +
  geom_segment(data = x, aes(x = xc, xend = XE0, y = ymid, yend = ymid),
               arrow = arrow(length = unit(1.4, "mm"), type = "closed"), colour = "grey55", linewidth = 0.3) +
  geom_rect(data = m, aes(xmin = X0, xmax = X1, ymin = ybot, ymax = ytop),
            fill = ifelse(m$step == n, "grey85", "grey96"), colour = "grey30", linewidth = 0.35) +
  geom_text(data = m, aes(x = xc, y = ymid + ld * LH / 2, label = t), size = 2.45, lineheight = 0.92,
            fontface = "bold", colour = "grey10", vjust = 0.5) +
  geom_text(data = m, aes(x = xc, y = ymid - lt * LH / 2, label = d), size = 2.35, lineheight = 0.92,
            colour = "grey15", vjust = 0.5) +
  geom_rect(data = x, aes(xmin = XE0, xmax = XE1, ymin = ymid - 0.33, ymax = ymid + 0.33),
            fill = "white", colour = "grey60", linewidth = 0.3, linetype = "22") +
  geom_text(data = x, aes(x = (XE0 + XE1) / 2, y = ymid + ld * LH / 2, label = t), size = 2.2, lineheight = 0.92,
            fontface = "bold", colour = "grey30") +
  geom_text(data = x, aes(x = (XE0 + XE1) / 2, y = ymid - lt * LH / 2, label = d), size = 2.15, lineheight = 0.92,
            colour = "grey30") +
  coord_cartesian(xlim = c(X0 - 0.05, XE1 + 0.05), ylim = c(y_of(n) - H - 0.05, 0.05), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))

save_figure(p, list(), "build/supp/figS_data_selection", "FigS_data_selection", width = 180, height = 150)
cat("saved\n")
