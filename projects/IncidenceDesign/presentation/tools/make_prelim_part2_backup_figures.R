# ============================================================
# Script: make_prelim_part2_backup_figures.R
# Purpose: Export Part II backup exhibits from Chapter 3 and saved summaries.
# Author: Andrew Walther
# Created: 2026-11-27
# Dependencies: ggplot2, Poppler (pdftocairo)
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
tools_dir <- dirname(normalizePath(script, mustWork = TRUE))
project <- normalizePath(file.path(tools_dir, "../.."), mustWork = TRUE)
chapter_dir <- file.path(project, "paper/thesis_chapter")
chapter <- readLines(file.path(chapter_dir, "Thesis_Chapter.qmd"), warn = FALSE)
out <- file.path(tools_dir, "../figures")
blue <- "#17365D"
pale <- "#E9F0F7"

#' Read a contiguous block of ampersand-delimited chapter table rows.
#' @param first,last One-based inclusive line numbers in Chapter 3.
#' @param fields Expected column count.
#' @return A character matrix with one row per chapter table row.
#' @examples
#' # chapter_rows(262, 270, 5) reads the grid benchmark.
chapter_rows <- function(first, last, fields) {
  lines <- sub(" *\\\\\\\\$", "", chapter[first:last])
  rows <- strsplit(lines, " & ", fixed = TRUE)
  stopifnot("Chapter table rows have unexpected fields" = all(lengths(rows) == fields))
  cells <- do.call(rbind, rows)
  cells <- gsub("$", "", cells, fixed = TRUE)
  cells <- gsub("2\\times2", "2×2", cells, fixed = TRUE)
  cells <- gsub("--", "–", cells, fixed = TRUE)
  cells
}

#' Export a page as a deck PNG at 190 dpi.
#' @param pdf Single-page PDF source.
#' @param stem PNG output path without its extension.
#' @return Invisibly, the PNG path.
#' @examples
#' # rasterize("source.pdf", "figures/output")
rasterize <- function(pdf, stem) {
  result <- system2("pdftocairo", c("-png", "-singlefile", "-r", "190",
                                  shQuote(pdf), shQuote(stem)))
  png <- paste0(stem, ".png")
  stopifnot("PDF rasterization failed" = result == 0L && file.size(png) > 0)
  invisible(png)
}

# Copy the chapter's vector graphics exactly before rasterizing them for slides.
chapter_graphics <- c(
  "03" = "fig_vs_srs_by_regime_queen",
  "05" = "fig_incidence_rejection_queen",
  "07" = "fig_igs_re_vs_srs",
  "08" = "fig_spread_vs_gain",
  "14" = "fig_power_vs_n",
  "19" = "fig_tau_sensitivity_6design_combined"
)
for (id in names(chapter_graphics)) {
  input <- file.path(chapter_dir, "figures", paste0(chapter_graphics[[id]], ".pdf"))
  stem <- file.path(out, paste0("prelim2_b", id))
  pdf <- paste0(stem, ".pdf")
  stopifnot("A named chapter figure could not be copied" = file.copy(input, pdf, overwrite = TRUE))
  rasterize(pdf, stem)
}

#' Write a vector exhibit and a slide PNG.
#' @param id Integer backup slide number.
#' @param draw Function that draws one page on the current graphics device.
#' @param width,height Figure dimensions in inches.
#' @return Invisibly, the generated vector PDF path.
#' @examples
#' # save_exhibit(1, function() grid::grid.text("Example"))
save_exhibit <- function(id, draw, width = 12.2, height = 6.6) {
  stem <- file.path(out, sprintf("prelim2_b%02d", id))
  pdf <- paste0(stem, ".pdf")
  if (cairo_available) {
    grDevices::cairo_pdf(pdf, width = width, height = height, family = "sans")
    tryCatch(draw(), finally = grDevices::dev.off())
  } else {
    tmp <- tempfile(fileext = ".pdf")
    on.exit(unlink(tmp), add = TRUE)
    grDevices::quartz(type = "pdf", file = tmp, width = width, height = height, family = "sans")
    tryCatch(draw(), finally = grDevices::dev.off())
    status <- system2("pdftocairo", c("-pdf", shQuote(tmp), shQuote(pdf)))
    stopifnot("Cairo PDF conversion failed" = status == 0L)
  }
  rasterize(pdf, stem)
  invisible(pdf)
}

#' Render chapter table cells with a shared header and aligned rows.
#' @param cells Character matrix of printed table values.
#' @param headers Column labels.
#' @param widths Relative column widths.
#' @param note Optional short summary or scope line below the table.
#' @param size Text size in points.
#' @param align_left Columns containing left-aligned text.
#' @param emphasis Row numbers to highlight.
#' @param new_page Whether to start a page before drawing the table.
#' @return Invisibly, draws one page on the current device.
#' @examples
#' # draw_table(matrix(c("SRS", "1.00"), 1), c("Design", "Ratio"), c(2, 1))
draw_table <- function(cells, headers, widths, note = "", size = 15,
                       align_left = 1L, emphasis = integer(), new_page = TRUE) {
  if (new_page) grid::grid.newpage()
  stopifnot(ncol(cells) == length(headers), length(headers) == length(widths))
  edges <- 0.025 + c(0, cumsum(widths) / sum(widths)) * 0.95
  columns <- seq_along(headers)
  x <- (edges[-length(edges)] + edges[-1L]) / 2
  x[align_left] <- edges[align_left] + 0.013
  just <- ifelse(columns %in% align_left, "left", "centre")
  bottom <- if (nzchar(note)) 0.13 else 0.045
  row_height <- (0.95 - bottom) / (nrow(cells) + 1)
  y <- 0.95 - (seq_len(nrow(cells) + 1) - 0.5) * row_height
  grid::grid.rect(0.5, y[1], .95, row_height, gp = grid::gpar(fill = blue, col = NA))
  for (j in columns) {
    grid::grid.text(headers[j], x[j], y[1], just = just[j],
                    gp = grid::gpar(col = "white", fontface = "bold", fontsize = size))
  }
  for (i in seq_len(nrow(cells))) {
    fill <- if (i %in% emphasis) pale else if (i %% 2L == 0) "#F5F7FA" else "white"
    grid::grid.rect(.5, y[i + 1L], .95, row_height, gp = grid::gpar(fill = fill, col = NA))
    for (j in columns) {
      grid::grid.text(cells[i, j], x[j], y[i + 1L], just = just[j],
                      gp = grid::gpar(col = "#192430", fontsize = size, lineheight = 1.03,
                                      fontface = if (i %in% emphasis) "bold" else "plain"))
    }
  }
  if (nzchar(note)) {
    grid::grid.text(note, .04, .068, just = "left",
                    gp = grid::gpar(col = blue, fontsize = size - 1))
  }
}

cairo_available <- nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))
if (!cairo_available) {
  stopifnot("Quartz is needed for the Cairo conversion fallback" = capabilities("aqua"))
  message("Base R Cairo could not load. Using Quartz followed by vector Cairo conversion.")
}
options(warn = 2)

# B1: Assignment rules and budgets. Chapter 3 lines 101–131, 412–439, 795–799, 894–895.
rules <- rbind(
  c("Incidence-Guided\nSaturation", "Rank four quadrants by mean incidence.\nRandomize within them at 80/60/40/20%.",
    "Rank four fixed regions by mean annual-rate rank;\nuse the same saturation sequence.", "50 / 29"),
  c("Saturation Quadrants", "Randomly assign 80/60/40/20%\nto four quadrants.",
    "Randomly assign the same percentages\nto four fixed regions.", "50 / 29.03"),
  c("Balanced Quartiles", "Rank by incidence. Randomize half in each\nquartile, with two random extra treatments.",
    "Stratify by annual-rate quartile. Randomize\nwithin strata with 29 treated in total.", "50 / 29"),
  c("Balanced Halves", "Rank by incidence. Randomize\n25 per half.",
    "Stratify by annual-rate half. Randomize 14\nin one half and 15 in the other.", "50 / 29"),
  c("Isolation Buffer", "Draw one cluster at a time. Exclude its\nneighbors from later draws.",
    "Use the same rule on the\nservice-area adjacency graph.", "21.4 / 15.89"),
  c("High Incidence Focus", "Treat the 50 highest incidence ranks.",
    "Treat the 29 highest annual incidence rates.", "50 / 29"),
  c("2×2 Blocking", "Form 25 blocks of four. Randomize\ntwo treatments per block.",
    "Form 14 nearby groups using geography, rank\nand population. Randomize about half per group.", "50 / 27–31"),
  c("Checkerboard", "Treat alternating grid cells.",
    "Visit most-connected clusters first. Assign\nthe arm with fewer assigned neighbors.", "50 / 27"),
  c("SRS", "Randomly treat 50 of 100.",
    "Randomly treat 29 of 58.", "50 / 29")
)
save_exhibit(1, function() draw_table(
  rules, c("Design", "Grid rule", "North Carolina rule", "Treated\nGrid / NC"),
  c(2.0, 3.4, 3.75, 1.05), "Budgets shown for queen neighbors. Decimal counts are assignment means.", 11.8,
  align_left = 1:3
), width = 13.4)

# B2: Queen benchmark with both omitted variants and SRS. Chapter 3 lines 251–270 and 283.
bench <- chapter_rows(262, 270, 5)
save_exhibit(2, function() draw_table(
  bench, c("Design", "Both arms\nMSE", "Both arms\nCoverage",
           "Control only\nMSE", "Control only\nCoverage"),
  c(2.5, 1, 1, 1, 1), "Queen grid, β = 1. Pooled mean MSE over both regimes: 0.090 for Saturation Quadrants and 0.091 for guided saturation.",
  size = 14, emphasis = match(c("Saturation Quadrants", "Balanced Halves"), bench[, 1])
))

# B9: Chapter 3 lines 512–532. Ratios pair each mean and worst-decile summary with the matching SRS summary.
risk <- chapter_rows(524, 532, 9)
save_exhibit(9, function() draw_table(
  risk, c("Design", "Grid both\nMean", "Grid both\nWorst 10%",
         "Grid control\nMean", "Grid control\nWorst 10%", "NC both\nMean",
         "NC both\nWorst 10%", "NC control\nMean", "NC control\nWorst 10%"),
  c(2.65, rep(1, 8)), "Queen neighbors. Below 1.00 favors the design over SRS in the same setting, regime, and summary.",
  size = 12.5, emphasis = match(c("High Incidence Focus", "Isolation Buffer"), risk[, 1])
), width = 13.4)

# B10: Chapter 3 lines 512, 525, 552–554 and 605.
save_exhibit(10, function() draw_table(
  rbind(c("Both arms", "3.81", "0.93", "3.68–4.44 ×"),
        c("Control only", "1.51", "1.03", "1.42–2.52 ×")),
  c("Spillover", "Grid risk study\nMSE / SRS", "NC risk study\nMSE / SRS",
    "NC sensitivity MSE /\nNC primary MSE"), c(1.15, 1.4, 1.4, 1.95),
  "The sensitivity sets τ = 1 rather than τ = 0. Within an NC planning year, this design admits one allocation.",
  size = 17
), height = 4.1)

# B11: Rook checkerboard. Chapter 3 lines 212 and 759–765.
sites <- expand.grid(row = 1:4, column = 1:4)
z <- (sites$row + sites$column) %% 2
adjacency <- with(sites, abs(outer(row, row, "-")) + abs(outer(column, column, "-")) == 1)
wz <- as.vector((adjacency / rowSums(adjacency)) %*% z)
stopifnot(all(wz == 1 - z), qr(cbind(1, z, wz))$rank == 2)
grids <- rbind(transform(sites, value = z, panel = "Treatment Z"),
               transform(sites, value = wz, panel = "Treated-neighbor fraction WZ"))
board_plot <- ggplot(grids, aes(column, row, fill = factor(value))) +
  geom_tile(colour = "white", linewidth = 1.4) +
  geom_text(aes(label = value, colour = factor(value)), size = 8, fontface = "bold") +
  scale_fill_manual(values = c("0" = "#DDE9F4", "1" = blue)) +
  scale_colour_manual(values = c("0" = blue, "1" = "white")) +
  coord_equal() + facet_wrap(vars(panel), nrow = 1) +
  labs(caption = "WZ = 1 − Z in every cell. The fitted treatment coefficient estimates β − ψ.") +
  theme_void(base_size = 23) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"),
        plot.caption = element_text(hjust = .5, margin = margin(t = 18)),
        plot.margin = margin(14, 17, 14, 17))
save_exhibit(11, function() print(board_plot), height = 5.6)

# B12: Both neighbor types, six detailed designs. Chapter 3 lines 1233–1247.
oracle <- rbind(chapter_rows(1233, 1238, 7), chapter_rows(1242, 1247, 7))
save_exhibit(12, function() draw_table(
  cbind(rep(c("Queen", "Rook"), each = 6), oracle),
  c("Neighbors", "Design", "With spillover\nMSE", "With\nBias", "With\nCoverage",
    "Omitting spillover\nMSE", "Omitting\nBias", "Omitting\nCoverage"),
  c(.85, 2.55, 1.35, .75, .9, 1.45, .8, .9),
  "Grid, β = 1. Rook Checkerboard is aliased, so both fits estimate β − ψ.", size = 11.8,
  align_left = 1:2
), width = 13.4)

# B13: Chapter 3 lines 1418 and 1452–1473. Table entries are SRS.
translation <- chapter_rows(1462, 1470, 11)
save_exhibit(13, function() draw_table(
  translation,
  c("Trained /\ncollege", "ICC", "SD", "Both, 29\nd = 0.2", "Both, 29\nd = 0.3",
    "Both, 58\nd = 0.2", "Both, 58\nd = 0.3", "Control, 29\nd = 0.2",
    "Control, 29\nd = 0.3", "Control, 58\nd = 0.2", "Control, 58\nd = 0.3"),
  rep(1, 11), "58 colleges, control only, d = 0.3, 25 trained per college, ICC 0.05: SRS power 0.53, guided saturation 0.64.",
  size = 11.8, emphasis = 5L
), width = 13.4)

# B16: Chapter 3 lines 1478, 1484–1500 and 1510–1525.
# The comparison at top describes the paired Wald and corrected t intervals.
# The main-simulation range and the separate participant-run size appear below.
intervals <- chapter_rows(1519, 1525, 9)
intervals[6, 1] <- "Checkerboard*"
save_exhibit(16, function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(y = .704, height = .59))
  draw_table(
    intervals, c("Design", "Grid queen\nWald", "Grid queen\nCorrected t",
                 "Grid rook\nWald", "Grid rook\nCorrected t", "NC both\nWald",
                 "NC both\nCorrected t", "NC control\nWald", "NC control\nCorrected t"),
    c(2.65, rep(1, 8)), "*Treatment is aliased for rook Checkerboard.",
    size = 11.8, new_page = FALSE
  )
  grid::popViewport()
  grid::pushViewport(grid::viewport(y = .207, height = .405))
  draw_table(
    rbind(c("Wald", "92.6–93.6%", "11.1–12.8%"),
          c("t reference distribution only", "93.2–94.1%", ""),
          c("Degrees-of-freedom SE only", "93.5–94.4%", ""),
          c("t and degrees-of-freedom SE", "94.1–94.9%", "4.4–5.4%")),
    c("Interval", "Main case study\n95% interval coverage",
      "Separate participation runs\nNull rejection, 15 colleges"),
    c(1.55, 1.2, 1.45), "Separate 500-fit run: corrected-t coverage 92.8–95.8%. Every method fell below 94% somewhere.",
    size = 11.8, emphasis = 4L, new_page = FALSE
  )
  grid::popViewport()
}, width = 13.4, height = 7.5)

# B17: Chapter 3 lines 1539–1556 and the aggregate summary behind the chapter table.
guidance_path <- file.path(project, "application/results/methods_ext_2026-10/summaries_v2/a3_guidance_ratio_to_srs.csv")
guidance <- read.csv(guidance_path)
guidance <- subset(guidance, Mechanism == "random" & Regime == "control_only" &
                     N %in% c(20L, 29L, 40L, 58L) & Design_ID %in% c(3L, 8L))
stopifnot("Expected eight ratios for the two saturation designs" = nrow(guidance) == 8L,
          !anyDuplicated(guidance[c("N", "Design_ID")]))
guidance$Design <- factor(guidance$Design_ID, levels = c(8L, 3L),
                          labels = c("Incidence-Guided Saturation", "Saturation Quadrants"))
stopifnot(
  identical(round(guidance$Ratio.Mean[order(guidance$Design, guidance$N)], 2),
            c(.99, .95, .91, .78, .99, .96, .90, .78))
)
guidance_plot <- ggplot(guidance, aes(N, Ratio.Mean, colour = Design, shape = Design)) +
  geom_hline(yintercept = 1, colour = "#555C64", linetype = "dashed") +
  annotate("text", x = 57, y = 1.011, label = "SRS", hjust = 1, size = 5) +
  geom_line(linewidth = 1.15) + geom_point(size = 3.75) +
  scale_colour_manual(values = c(blue, "#B55519")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = c(20, 29, 40, 58)) +
  labs(x = "Participating colleges", y = "Mean MSE / SRS", colour = NULL, shape = NULL,
       caption = "Control-only spillover, random volunteering, β = 1") +
  theme_minimal(base_size = 19) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_exhibit(17, function() print(guidance_plot))

# B18: Chapter 3 lines 556–560 and 1574–1580.
save_exhibit(18, function() draw_table(
  rbind(c("Maximum likelihood, spatial lag or CAR", "0.76–0.82 × SRS MSE for the saturation designs\nunder control-only spillover."),
        c("CAR fit to spatial lag outcomes, ρ = 0.5", "CAR targets a different treatment quantity.\nBias: +0.110 under both arms, +0.205 under control only."),
        c("Bayesian spatial lag fit", "Posterior means correlate 0.999 with\nmaximum likelihood; coverage 0.946–0.953."),
        c("Bayesian CAR fit to spatial lag outcomes", "Even among chains meeting diagnostics,\ncontrol-only bias +0.219 and coverage 0.877.")),
  c("Comparison", "Result"), c(1.02, 1.38), size = 16, align_left = 1:2
), height = 5.5)

expected_ids <- setdiff(seq_len(19), c(4L, 6L, 15L))
expected <- file.path(out, c(sprintf("prelim2_b%02d.pdf", expected_ids),
                             sprintf("prelim2_b%02d.png", expected_ids)))
stopifnot("Backup export is incomplete" = all(file.size(expected) > 0))
cat("Wrote and verified", length(expected_ids), "backup exhibit pairs.\n")
