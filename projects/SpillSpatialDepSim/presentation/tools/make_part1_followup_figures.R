# ============================================================
# Script: make_part1_followup_figures.R
# Purpose: Draw the 2x4 allocations behind the box-plot outliers and the error tiers of
#          the control-only, rho = 0.01, psi = 0.5 scatter (prelim Part I backup slides).
# Author: Andrew Walther
# Created: 2026-12-05
# Dependencies: dplyr, ggplot2, ragg
# ============================================================
# Run from the SpillSpatialDepSim project directory:
#   Rscript presentation/tools/make_part1_followup_figures.R
# Reads the saved per-allocation results through load_results.R (read-only). Writes
#   presentation/figures/fig_followup_all_allocations.png,
#   presentation/figures/followup_allocations.csv (one row per allocation) and
#   followup_allocation_tiers.csv (numbers quoted in the backup notes).

suppressPackageStartupMessages(library(ggplot2))
source("presentation/tools/load_results.R")

navy <- "#13294B"; amber <- "#FBAF3D"; light <- "#E1E5EA"
CO <- spill_labels[["TrtNoSpill"]]
nb <- sim_neighbors("2x4")
combos <- combn(1:8, 4, simplify = FALSE)

## Allocation table, one row per balanced 2x4 allocation ----
d <- subset(all_alloc, grid == "2x4" & spill == CO & Psi == 0.5 & Rho == 0.01)
raw <- read.csv(csv_path("TrtNoSpill", "2x4", 0.5, 0.01))
stopifnot(nrow(d) == 70L, nrow(raw) == 70L)
d$bias <- raw$bias[d$combo]
d$trt <- sapply(combos[d$combo], paste, collapse = "")
d$all_exposed <- collin$collinear_CO[collin$grid == "2x4"][d$combo]
# Treated clusters in the four end-column clusters (1, 2, 7, 8): each has two rook neighbors.
d$end_trt <- sapply(combos[d$combo], function(t) sum(t %in% c(1, 2, 7, 8)))
d$n_exposed <- sapply(combos[d$combo], function(t)
  sum(sapply(setdiff(1:8, t), function(k) any(nb[[as.character(k)]] %in% t))))
stopifnot(all((d$n_exposed == 4) == d$all_exposed))

## Grid geometry: cluster 1 is top right, 2 below it, 3 left of 1 (frozen 2x4 script) ----
pos <- data.frame(id = 1:8, x = 5 - ceiling((1:8) / 2), y = ifelse((1:8) %% 2 == 1, 2, 1))

#' Long table of cells for a set of allocations.
#' @param rows Rows of d to draw. @param label Panel labels, same length as rows.
#' @return Data frame with panel, x, y, status.
make_cells <- function(rows, label) {
  do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
    t <- combos[[rows$combo[i]]]
    st <- sapply(1:8, function(k) if (k %in% t) "Intervention"
                 else if (any(nb[[as.character(k)]] %in% t)) "Control, exposed" else "Control, unexposed")
    data.frame(panel = i, pos, status = st)
  }))
}
status_levels <- c("Intervention", "Control, exposed", "Control, unexposed")
draw <- function(cells, ncol, labs_order, end_bands = TRUE) {
  # Facet on the integer key so repeated labels (e.g. two allocations at MSE 0.70) stay separate panels.
  cells$panel <- factor(cells$panel, levels = seq_along(labs_order))
  names(labs_order) <- seq_along(labs_order)
  cells$status <- factor(cells$status, levels = status_levels)
  ggplot(cells, aes(x, y, fill = status)) +
    geom_tile(colour = "white", linewidth = 1.6, width = 1, height = 1) +
    facet_wrap(vars(panel), ncol = ncol, labeller = as_labeller(labs_order)) + coord_equal() +
    scale_fill_manual(NULL, values = c("Intervention" = navy, "Control, exposed" = amber,
                                       "Control, unexposed" = light), drop = TRUE) +
    theme_void(base_size = 20) +
    theme(legend.position = "bottom", strip.text = element_text(size = 19, margin = margin(b = 5, t = 4)),
          panel.spacing = grid::unit(10, "pt"))
}

d$variance <- raw$variance[d$combo]
d$outlier <- d$MSE %in% boxplot.stats(d$MSE)$out
write.csv(d[order(-d$MSE), c("combo", "trt", "MSE", "bias", "variance", "is_BSS", "all_exposed", "n_exposed",
                             "end_trt", "outlier")],
          "presentation/figures/followup_allocations.csv", row.names = FALSE)

## Figure 2: error tiers among the allocations that expose every control ----
a <- d[d$all_exposed, ]
a$tier <- cut(a$end_trt, c(-1, 1, 2, 4), labels = c("0 to 1", "2", "3 to 4"))
tier_tab <- do.call(rbind, lapply(split(a, a$tier), function(g) data.frame(
  end_clusters_treated = g$tier[1], n = nrow(g), mse_min = min(g$MSE), mse_max = max(g$MSE),
  bias_min = min(g$bias), bias_max = max(g$bias), n_BSS = sum(g$is_BSS))))
write.csv(tier_tab, "presentation/figures/followup_allocation_tiers.csv", row.names = FALSE)
print(tier_tab)
stopifnot(sum(tier_tab$n) == 48L, tier_tab$n == c(9, 26, 13))
# The tiers do not overlap in MSE
stopifnot(tier_tab$mse_max[1] < tier_tab$mse_min[2], tier_tab$mse_max[2] < tier_tab$mse_min[3])
# Lowest, median and highest MSE allocation in each tier
pick <- do.call(rbind, lapply(split(a, a$tier), function(g) {
  g <- g[order(g$MSE), ]; g[c(1, ceiling(nrow(g) / 2), nrow(g)), ]
}))
pick$tierlab <- sprintf("%s end-column clusters treated", pick$tier)
lab2 <- sprintf("MSE %.2f%s", pick$MSE, ifelse(pick$is_BSS, " (BSS)", ""))

## Figure 3: selected examples (two largest errors, BSS, four lowest errors) ----
big <- d[order(-d$MSE), ][1:2, ]
bss <- d[d$is_BSS, ]; bss <- bss[order(bss$MSE), ]
small <- d[order(d$MSE), ][1:4, ]
ex <- rbind(big, bss, small)
grp <- c("Largest errors", "Largest errors", "BSS", "BSS", rep("Smallest errors", 4))
lab3 <- sprintf("%s: MSE %.2f", grp, ex$MSE)
p3 <- draw(make_cells(ex, lab3), 4, lab3) +
  theme_void(base_size = 17) +
  theme(legend.position = "bottom", strip.text = element_text(size = 17, margin = margin(b = 4, t = 4)),
        panel.spacing = grid::unit(10, "pt"))
ggsave("presentation/figures/fig_followup_examples.png", p3, width = 13, height = 4.6, dpi = 150,
       bg = "white", device = ragg::agg_png)
