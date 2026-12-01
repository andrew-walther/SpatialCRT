# ============================================================
# Script: make_prelim2_main_figures.R
# Purpose: Build the new Part II main exhibits from saved aggregate results and figures.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2, grid, png, ragg
# ============================================================
#
# From the IncidenceDesign root:
# Rscript --vanilla presentation/tools/make_prelim2_main_figures.R
#
# All inputs are saved aggregate results, approved illustrations, or chapter
# facts. The script reads no county-level records and runs no simulation.

suppressPackageStartupMessages(library(ggplot2))
out <- "presentation/figures"
chapter_figures <- "paper/thesis_chapter/figures"
stopifnot(dir.exists(out))
navy <- "#13294B"
control <- "#E0E7EF"
treated <- "#1F5FA6"
border <- "#B5C9DA"

# Check the device by opening an actual PDF. Some macOS R installations report
# Cairo support even when the required XQuartz libraries are unavailable.
cairo_probe <- tempfile(fileext = ".pdf")
cairo_ok <- tryCatch({
  suppressWarnings(grDevices::cairo_pdf(cairo_probe))
  if (grDevices::dev.cur() > 1L) {
    grid::grid.newpage()
    grDevices::dev.off()
  }
  file.exists(cairo_probe) && file.info(cairo_probe)$size > 0L
}, error = function(e) FALSE)
unlink(cairo_probe)
if (!cairo_ok && !capabilities("aqua")) stop("No Cairo or Quartz PDF device is available.")
if (!cairo_ok) message("Cairo PDF is unavailable. Using the macOS Quartz PDF device.")

#' Export a Part II exhibit from a drawing function.
#' @param stem Filename suffix after prelim2_main_, without extension.
#' @param draw Function that draws on the active device.
#' @param w,h Width and height in inches.
#' @return The two output paths, invisibly.
#' @examples
#' \dontrun{export_exhibit("colleges_needed", function() print(n80_plot), 14, 6)}
export_exhibit <- function(stem, draw, w, h) {
  paths <- file.path(out, paste0("prelim2_main_", stem, c(".pdf", ".png")))
  if (cairo_ok) {
    grDevices::cairo_pdf(paths[1L], width = w, height = h)
  } else {
    grDevices::quartz(type = "pdf", file = paths[1L], width = w, height = h)
  }
  tryCatch(draw(), finally = grDevices::dev.off())
  ragg::agg_png(paths[2L], width = w, height = h, units = "in", res = 165, background = "white")
  tryCatch(draw(), finally = grDevices::dev.off())
  if (!all(file.exists(paths)) || any(file.info(paths)$size <= 0L)) stop("Could not save ", stem)
  invisible(paths)
}

# II.1 · Annual incidence maps ----
# This is the existing chapter exhibit of rates aggregated to 58 service areas
# (Chapter 3, lines 396–405). Use the source PNG byte-for-byte in the deck.
observed_png <- file.path(chapter_figures, "real_sud/observed_years.png")
observed <- png::readPNG(observed_png, native = TRUE)
observed_paths <- export_exhibit("observed_years", function() {
  grid::grid.newpage()
  grid::grid.raster(observed, width = 1, height = 1, interpolate = TRUE)
}, 11, 11 * nrow(observed) / ncol(observed))
stopifnot(file.copy(observed_png, observed_paths[2L], overwrite = TRUE),
          identical(tools::md5sum(observed_png)[[1L]], tools::md5sum(observed_paths[2L])[[1L]]))

# II.5 · Example assignments on the 10 × 10 grid ----
# Reuse the exact illustrative assignments from code/25_design_assignment_figures.R.
# Crop the original panel rectangles and typeset the names and families at slide
# size. Check the source dimensions before using the stored pixel coordinates.
design_names <- c(
  `1` = "Checkerboard", `2` = "High Incidence Focus", `4` = "Isolation Buffer",
  `5` = "2×2 Blocking", `6` = "Balanced Quartiles", `8` = "Incidence-Guided Saturation",
  `9` = "Simple Random Sampling"
)
grid_examples <- png::readPNG(file.path(out, "design_assignments_panels_wide.png"))
stopifnot(identical(dim(grid_examples)[1:2], c(1159L, 2200L)))
xs <- c(188L, 648L, 1108L, 1568L)
ys <- c(80L, 604L)
original_ids <- c("incidence", "8", "6", "4", "2", "5", "1", "9")
reordered <- match(c("8", "6", "4", "incidence", "2", "5", "1", "9"), original_ids)
titles <- c(unname(design_names[c("8", "6", "4")]), "Incidence surface",
            unname(design_names[c("2", "5", "1", "9")]))
export_exhibit("design_assignments", function() {
  grid::grid.newpage()
  centers <- c(0.1375, 0.3792, 0.6208, 0.8625)
  # Column headers on navy bands so they read as group labels, not panel titles
  for (cx in centers) {
    grid::grid.roundrect(cx, 0.977, width = 0.225, height = 0.046,
                         r = grid::unit(0.25, "snpc"), gp = grid::gpar(fill = navy, col = NA))
  }
  grid::grid.text(c("Incidence-Guided", "Balance", "Separation", "Reference"),
                  centers, 0.977, gp = grid::gpar(col = "white", fontsize = 20, fontface = "bold"))
  for (i in seq_along(reordered)) {
    from <- reordered[i] - 1L
    col <- xs[from %% 4L + 1L]
    row <- ys[from %/% 4L + 1L]
    panel <- as.raster(grid_examples[row:(row + 442L), col:(col + 442L), ])
    x <- centers[(i - 1L) %% 4L + 1L]
    top <- (i <= 4L)
    grid::grid.text(titles[i], x, if (top) 0.924 else 0.495,
                    gp = grid::gpar(col = navy, fontsize = 16))
    grid::grid.raster(panel, x, if (top) 0.711 else 0.285,
                      width = grid::unit(2.45, "in"), height = grid::unit(2.45, "in"),
                      interpolate = FALSE)
  }
  grid::grid.rect(x = c(0.25, 0.36), y = 0.054, width = 0.014, height = 0.024,
                  gp = grid::gpar(fill = c("white", treated), col = border))
  grid::grid.text(c("Control", "Treated"), c(0.265, 0.375), 0.054, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 15))
  grid::grid.raster(as.raster(matrix(gray(seq(1, 0.14, length.out = 120)), nrow = 1)),
                    x = 0.665, y = 0.054, width = 0.13, height = 0.022, interpolate = TRUE)
  grid::grid.text(c("Lower incidence", "Higher incidence"), c(0.595, 0.735), 0.054,
                  hjust = c(1, 0), gp = grid::gpar(col = navy, fontsize = 15))
}, 14, 6.5)

# II.6 · Evaluation criteria ----
# Chapter 3, lines 144–174 and 456–460; cluster counts are the grid and case-study
# sizes, rather than numbers of participants in any one allocation.
export_exhibit("evaluation", function() {
  grid::grid.newpage()
  centers <- c(0.18, 0.50, 0.82)
  grid::grid.rect(centers, 0.57, width = 0.29, height = 0.38,
                  gp = grid::gpar(fill = "#ECF4FA", col = border, lwd = 1.2))
  grid::grid.text(c("Average error (MSE)", "95% t-interval coverage", "Worst 10% of allocations"),
                  centers, 0.57, gp = grid::gpar(col = navy, fontsize = 19, fontface = "bold"))
  grid::grid.text("Grid: 100 clusters. North Carolina: 58 service areas.", 0.5, 0.20,
                  gp = grid::gpar(col = navy, fontsize = 17))
}, 13.7, 4.0)

# II.8 · Example assignments on the North Carolina map ----
# The source already shows the six main designs and SRS. Reuse the exact
# 58-service-area maps from nc_design_examples.R and omit the example counts.
nc_examples <- png::readPNG(file.path(out, "nc_design_examples.png"))
stopifnot(identical(dim(nc_examples)[1:2], c(750L, 2400L)))
nc_names <- unname(design_names[c("8", "6", "4", "2", "5", "1", "9")])
export_exhibit("nc_examples", function() {
  grid::grid.newpage()
  for (i in seq_along(nc_names)) {
    start_col <- 600L * ((i - 1L) %% 4L) + 1L
    top <- i <= 4L
    rows <- if (top) 144L:360L else 419L:638L
    panel <- as.raster(nc_examples[rows, start_col:(start_col + 599L), ])
    x <- (((i - 1L) %% 4L) + 0.5) / 4
    grid::grid.text(nc_names[i], x, if (top) 0.914 else 0.495,
                    gp = grid::gpar(col = navy, fontsize = 13, fontface = "bold"))
    grid::grid.raster(panel, x, if (top) 0.714 else 0.294, width = 0.245, interpolate = TRUE)
  }
  grid::grid.rect(x = 0.798, y = c(0.346, 0.242), width = 0.017, height = 0.056,
                  gp = grid::gpar(fill = c(control, treated), col = NA))
  grid::grid.text(c("Control", "Treated"), 0.817, c(0.346, 0.242), just = "left",
                  gp = grid::gpar(col = navy, fontsize = 15))
}, 16, 4.45)

# II.11 · Colleges needed for 80% power ----
# Use the corrected t + df threshold convention in Chapter 3 (1418–1446).
# Code Tau is paper β, code Beta is paper τ, and spillover ψ = Kappa × β.
power_dir <- "application/results/methods_ext_2026-10/summaries_v2"
design_ids <- as.integer(names(design_names))
settings <- read.csv(file.path(power_dir, "a3_settings.csv"))
power_58 <- subset(settings, Design_ID %in% design_ids & Mechanism == "random" &
                     N == 58 & Beta == 0 & Tau == 1 & Kappa == 0.8 & Rho == 0.5 &
                     Regime == "control_only")
stopifnot(nrow(power_58) == 28L, !anyNA(power_58$Power_Tdf),
          all(table(power_58$Design_ID, power_58$Year) == 1L),
          all(power_58$Power_Tdf < 0.8))
mean_58 <- aggregate(Power_Tdf ~ Design_ID, power_58, mean)
headline <- setNames(mean_58$Power_Tdf, mean_58$Design_ID)
stopifnot(identical(unname(round(100 * headline[c("9", "8")], 1)), c(51.8, 63.3)))
message(sprintf("Control-only spillover, β = 1, 58 colleges: SRS %.1f%%; guided saturation %.1f%%.",
                100 * headline[["9"]], 100 * headline[["8"]]))

n80_summary <- read.csv(file.path(power_dir, "a3_n80_summary.csv"))
n80 <- subset(n80_summary, Design_ID %in% design_ids & Rho == 0.5 & Kappa == 0.8 &
                ((Regime == "both" & Tau == 1) | (Regime == "control_only" & Tau == 1.5)))
stopifnot(nrow(n80) == 14L, all(table(n80$Design_ID, n80$Regime) == 1L))
reached <- is.finite(n80$N80_Tdf_Mean)
stopifnot(all(reached == (n80$N80_Tdf_Years_Above58 == 0L)))
n80$mean_colleges <- ifelse(reached, ceiling(n80$N80_Tdf_Mean), 58)
n80$label <- ifelse(reached, as.character(n80$mean_colleges),
                   sprintf(">58 (%d/4)", n80$N80_Tdf_Years_Above58))
n80$label_x <- ifelse(reached, ceiling(n80$N80_Tdf_Max), 58) + 1.4
n80$threshold <- factor(ifelse(reached, "Reached in all four years", "Below target in at least one year"))
row_order <- rev(sort(design_ids))
n80$Design <- factor(n80$Design_ID, levels = row_order, labels = unname(design_names[as.character(row_order)]))
reached_n80 <- n80[reached, ]
reached_n80$lo <- ceiling(reached_n80$N80_Tdf_Min)
reached_n80$hi <- ceiling(reached_n80$N80_Tdf_Max)
stopifnot(all(reached_n80$lo <= reached_n80$mean_colleges),
          all(reached_n80$hi >= reached_n80$mean_colleges),
          identical(range(reached_n80$mean_colleges[reached_n80$Regime == "both"]), c(35, 37)),
          identical(range(reached_n80$mean_colleges[reached_n80$Regime == "control_only"]), c(28, 32)))
panel_labels <- c(both = "Both arms · β = 1", control_only = "Controls only · β = 1.5")
n80_plot <- ggplot(n80, aes(mean_colleges, Design, fill = threshold)) +
  geom_col(width = 0.70, orientation = "y") +
  geom_vline(xintercept = 58, linetype = "dashed", colour = "#5D6872", linewidth = 0.5) +
  geom_errorbar(data = reached_n80, aes(xmin = lo, xmax = hi), orientation = "y",
                linewidth = 0.55, width = 0.27, colour = navy) +
  geom_text(aes(x = label_x, label = label), hjust = 0, colour = navy, size = 9.0) +
  facet_wrap(~Regime, labeller = as_labeller(panel_labels)) +
  scale_x_continuous(breaks = c(0, 20, 40, 58), limits = c(0, 88)) +
  scale_fill_manual(values = c("Reached in all four years" = "#8BBADC",
                               "Below target in at least one year" = "#E5E9EE"), name = NULL) +
  labs(x = "Colleges needed for 80% power", y = NULL) +
  theme_minimal(base_size = 27) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), axis.text = element_text(size = 26, colour = navy),
        legend.text = element_text(size = 26),
        strip.text = element_text(face = "bold", size = 27, colour = navy))
export_exhibit("colleges_needed", function() print(n80_plot), 18, 7.5)

# II.12 · Guidance by expected spillover and recruitment ----
# Phrasing follows the revised Chapter 3 discussion, lines 597–629.
export_exhibit("guidance", function() {
  grid::grid.newpage()
  rows <- c(0.76, 0.47)
  grid::grid.segments(0.035, 0.615, 0.965, 0.615, gp = grid::gpar(col = border))
  grid::grid.text(c("Controls only, most join", "Both arms"), 0.05, rows, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 21, fontface = "bold"))
  grid::grid.text(c("Consider saturation", "SRS or saturation"), 0.56, rows, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 21))
  grid::grid.text("Controls only, ≤30 colleges: similar MSE for saturation and SRS.", 0.5, 0.18,
                  gp = grid::gpar(col = navy, fontsize = 18))
}, 13.8, 4.1)
