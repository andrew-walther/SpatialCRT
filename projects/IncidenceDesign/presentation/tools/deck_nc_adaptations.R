# ============================================================
# Script: deck_nc_adaptations.R
# Purpose: Slide-sized figure of the seven example NC assignments, with a short label under
#          each map that states how the design was adapted from the grid to the NC map.
# Author: Andrew Walther
# Created: 2026-12-01
# Dependencies: ggplot2 (grid), png, ragg
# ============================================================
# Run from the project root:  Rscript presentation/tools/deck_nc_adaptations.R
#
# The maps are the same cropped panels of presentation/figures/nc_design_examples.png that
# make_prelim2_main_figures.R uses. The adaptation rules follow Chapter 3 (case-study
# design section): number of treated clusters and rules are as stated there. Nothing is
# simulated. Drawn at 100 pixels per inch so a 15 pt label is about 21 px on the slide.

navy <- "#13294B"; control <- "#E0E7EF"; treated <- "#1F5FA6"
src <- png::readPNG("presentation/figures/nc_design_examples.png")
stopifnot(identical(dim(src)[1:2], c(750L, 2400L)))

designs <- data.frame(
  name = c("Incidence-Guided Saturation", "Balanced Quartiles", "Isolation Buffer",
           "High Incidence Focus", "2×2 Blocking", "Checkerboard", "Simple Random Sampling"),
  rule = c("Four fixed regions treated at 80, 60, 40 and 20%, highest to lowest incidence rank",
           "Clusters stratified by annual incidence rank; 29 of 58 treated",
           "Random set of treated clusters with no two adjacent",
           "The 29 clusters with the highest annual incidence",
           "14 groups of similar nearby clusters; half of each treated",
           "Greedy alternation from most to fewest neighbors",
           "Random 29 of 58 clusters"),
  stringsAsFactors = FALSE)

ragg::agg_png("presentation/figures/nc_adaptations_deck.png", width = 17.3, height = 8.6,
              units = "in", res = 100, background = "white")
grid::grid.newpage()
for (i in seq_len(nrow(designs))) {
  start_col <- 600L * ((i - 1L) %% 4L) + 1L
  top <- i <= 4L
  rows <- if (top) 144L:360L else 419L:638L
  panel <- as.raster(src[rows, start_col:(start_col + 599L), ])
  x <- (((i - 1L) %% 4L) + 0.5) / 4
  grid::grid.text(designs$name[i], x, if (top) 0.965 else 0.525,
                  gp = grid::gpar(col = navy, fontsize = 17, fontface = "bold"))
  grid::grid.raster(panel, x, if (top) 0.84 else 0.40, width = 0.235, interpolate = TRUE)
  grid::grid.text(paste(strwrap(designs$rule[i], 34), collapse = "\n"), x,
                  if (top) 0.72 else 0.28, vjust = 1,
                  gp = grid::gpar(col = "#222222", fontsize = 15, lineheight = 1.05))
}
grid::grid.rect(x = 0.80, y = c(0.42, 0.33), width = 0.018, height = 0.06,
                gp = grid::gpar(fill = c(control, treated), col = NA))
grid::grid.text(c("Control", "Treated"), 0.82, c(0.42, 0.33), just = "left",
                gp = grid::gpar(col = navy, fontsize = 17))
invisible(dev.off())
cat("Wrote presentation/figures/nc_adaptations_deck.png\n")
