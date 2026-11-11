# R packages used by R/ (tested with R 4.4.1 and the versions below). Run once: Rscript install_R_packages.R
pkgs <- c(arrow = "23.0.1.1", cowplot = "1.1.3", dplyr = "1.1.4", emmeans = "2.0.2", forcats = "1.0.0",
          ggbeeswarm = "0.7.3", ggplot2 = "3.5.1", ggrepel = "0.9.6", lme4 = "1.1.37", lmerTest = "3.2.1",
          patchwork = "1.3.0", png = "0.1.9", ragg = "1.3.3", scales = "1.3.0", svglite = "2.1.3",
          tibble = "3.2.1", tidyr = "1.3.1", wesanderson = "0.3.7")
missing <- setdiff(names(pkgs), rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
for (p in names(pkgs)) {
  v <- as.character(packageVersion(p))
  if (v != pkgs[[p]]) message(sprintf("%-12s installed %s, tested with %s", p, v, pkgs[[p]]))
}
