# ============================================================
# Script: make_lin_design_exhibit.R
# Purpose: Draw assignment and spillover examples for the standalone talk.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2, dplyr, ragg
# ============================================================
# Run from SpillSpatialDepSim/: Rscript presentation/tools/make_lin_design_exhibit.R

suppressPackageStartupMessages(library(ggplot2))
source("presentation/tools/load_results.R")

# Layouts and rook exposure ----
# District numbers run down columns from right to left in the frozen simulation.
neighbors <- sim_neighbors("2x4")
districts <- data.frame(id = as.integer(names(neighbors)))
districts$row <- (districts$id - 1L) %% 2L + 1L
districts$column <- 4L - (districts$id - 1L) %/% 2L
rook_distance <- abs(outer(districts$row, districts$row, "-")) +
  abs(outer(districts$column, districts$column, "-"))
stopifnot(all(vapply(seq_along(neighbors), function(i) {
  same_neighbors <- districts$id[rook_distance[i, ] == 1L]
  setequal(same_neighbors, neighbors[[i]])
}, logical(1))))

allocations <- combn(districts$id, nrow(districts) / 2L, simplify = FALSE)
# Start with the same top-left intervention tile as the prelim checkerboard.
top_left <- districts$id[districts$row == 1L & districts$column == 1L]
checkerboards <- allocations[bss_idx[["2x4"]]]
checkerboard <- Filter(function(ids) top_left %in% ids, checkerboards)[[1L]]
adjacent <- districts$id[districts$column <= 2L]
stopifnot(sum(districts$id %in% checkerboard) == sum(districts$id %in% adjacent),
          !any(vapply(checkerboard, function(id) {
            any(neighbors[[as.character(id)]] %in% checkerboard)
          }, logical(1))))

panel_titles <- c("Block stratified sampling", "One simple random draw",
                  "Control-only spillover", "Spillover into both arms")

#' Label the treatment and spillover status for one schematic panel.
#' @param treated Integer district labels assigned to intervention.
#' @param panel One of the four facet headings in panel_titles.
#' @param eligible Logical vector identifying districts eligible for exposure.
#' @return Data frame of tile coordinates, treatment arms and exposure flags.
#' @examples
#' dontrun{panel_tiles(adjacent, panel_titles[4], rep(TRUE, nrow(districts)))}
panel_tiles <- function(treated, panel, eligible) {
  data.frame(
    districts,
    panel = factor(panel, levels = panel_titles),
    arm = ifelse(districts$id %in% treated, "Intervention", "Control"),
    exposed = eligible & vapply(neighbors, function(ids) any(ids %in% treated), logical(1))
  )
}

control_only <- panel_tiles(adjacent, panel_titles[3], !districts$id %in% adjacent)
both_arms <- panel_tiles(adjacent, panel_titles[4], rep(TRUE, nrow(districts)))
stopifnot(all(control_only$exposed == (districts$column == 3L)),
          all(both_arms$exposed == (districts$column <= 3L)),
          identical(control_only$arm, both_arms$arm))

tiles <- rbind(
  panel_tiles(checkerboard, panel_titles[1], FALSE),
  panel_tiles(adjacent, panel_titles[2], FALSE),
  control_only,
  both_arms
)

# Export the standalone conference figure ----
navy <- "#13294B"
exhibit <- ggplot(tiles, aes(column, -row)) +
  geom_tile(aes(fill = arm), linewidth = 2, colour = "white") +
  geom_point(data = subset(tiles, exposed), aes(shape = "Exposed to spillover"),
             size = 9, stroke = 1.2, fill = "#FBAF3D", colour = navy) +
  facet_wrap(~ panel, ncol = 2) +
  coord_equal(expand = FALSE) +
  scale_fill_manual(NULL, breaks = c("Intervention", "Control"),
                    values = c(Intervention = navy, Control = "#E1E5EA")) +
  scale_shape_manual(NULL, values = c("Exposed to spillover" = 21)) +
  guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme_void(base_size = 22) +
  theme(legend.position = "bottom",
        legend.key.width = grid::unit(1.1, "cm"),
        legend.spacing.x = grid::unit(0.25, "cm"),
        legend.text = element_text(colour = navy),
        strip.text = element_text(face = "bold", colour = navy, margin = margin(b = 6)),
        panel.spacing = grid::unit(0.28, "in"),
        plot.margin = margin(7, 12, 7, 12))

output <- "presentation/figures/fig_lin_design_and_exposure.png"
ggsave(output, exhibit, width = 15, height = 6.35, dpi = 160,
       device = ragg::agg_png, bg = "white")
stopifnot(file.info(output)$size > 0)
