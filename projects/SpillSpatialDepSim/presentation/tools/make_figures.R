# ============================================================
# Script: presentation/tools/make_figures.R
# Purpose: Build the slide-sized figures for the Project 1 talk from the saved
#          per-allocation beta-hat MSE results (no hand-typed numbers).
# Author: Andrew Walther
# Created: 2026-10-25 (slide-sized versions 2026-10-28)
# Dependencies: ggplot2, dplyr, ragg, patchwork, png, sf, tigris (NC county shapes; downloaded once, then cached)
# ============================================================
# Run from the project root (SpillSpatialDepSim/):
#   Rscript presentation/tools/make_figures.R
# To rebuild only the prelim additions without touching older figures or maps:
#   Rscript presentation/tools/make_figures.R --prelim-only
# To rebuild only named figures (comma-separated file names):
#   Rscript presentation/tools/make_figures.R --only=fig_places.png
# Inputs are read through presentation/tools/load_results.R (read-only).
# Outputs go to presentation/figures/. Figures carry no titles or notes; the
# slide title carries the claim. Sizes are for a 1920x1080 slide.

suppressMessages({library(ggplot2); library(dplyr)})
source("presentation/tools/load_results.R")

out_dir <- "presentation/figures"
prelim_only <- "--prelim-only" %in% commandArgs(trailingOnly = TRUE)
# --only=a.png,b.png writes just those files; every other save_png() call is skipped.
only_arg <- grep("^--only=", commandArgs(trailingOnly = TRUE), value = TRUE)
only_files <- if (length(only_arg)) strsplit(sub("^--only=", "", only_arg), ",")[[1]] else character(0)
navy <- "#13294B"; carolina <- "#4B9CD3"; gray <- "#7D8590"; light <- "#E1E5EA"
design_cols <- c("Simple random sampling" = gray, "Block stratified sampling" = navy)

#' Save a figure as a PNG with ragg (sharp text at slide size).
#' @param p ggplot object. @param file File name in out_dir. @param w,h Inches.
#' @return Path, invisibly.
save_png <- function(p, file, w, h) {
  path <- file.path(out_dir, file)
  if (prelim_only) return(invisible(path))
  if (length(only_files) && !file %in% only_files) return(invisible(path))
  ggsave(path, p, width = w, height = h, dpi = 150, bg = "white", device = ragg::agg_png)
  invisible(path)
}

theme_slide <- function(base = 19) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(), legend.position = "top",
          strip.text = element_text(face = "bold", hjust = 0, size = rel(0.95)),
          axis.title = element_text(size = rel(0.9)), legend.text = element_text(size = rel(0.95)))
}
rho_lab <- function(r) ifelse(r == 0, "No spatial dependence (ρ = 0)", "Spatial dependence (ρ = 0.01)")

if (!prelim_only) write.csv(rank_tab, file.path(out_dir, "bss_rank_among_srs.csv"), row.names = FALSE)

# Figure 1: every 2x4 allocation at psi = 0.5, BSS marked ----
# One row per spillover type x rho; square-root x scale, free per row, because
# the four settings differ by an order of magnitude.
d1 <- all_alloc %>% filter(grid == "2x4", Psi == 0.5) %>%
  mutate(panel = factor(sprintf("%s · %s", spill, rho_lab(Rho)),
                        levels = c(sprintf("%s · %s", spill_labels[1], rho_lab(c(0.01, 0))),
                                   sprintf("%s · %s", spill_labels[2], rho_lab(c(0.01, 0))))),
         design = ifelse(is_BSS, "Block stratified sampling", "Simple random sampling"))
set.seed(1)  # vertical jitter only, for legibility
p1 <- ggplot(d1, aes(x = MSE, y = 0)) +
  geom_jitter(data = filter(d1, !is_BSS), aes(colour = design, shape = design),
              width = 0, height = 0.25, alpha = 0.7, size = 3.4) +
  geom_point(data = filter(d1, is_BSS), aes(colour = design, shape = design), fill = navy, size = 6) +
  scale_colour_manual(NULL, values = design_cols,
                      labels = c("Block stratified sampling", "Simple random sampling")) +
  scale_shape_manual(NULL, values = c("Simple random sampling" = 16, "Block stratified sampling" = 23),
                     labels = c("Block stratified sampling", "Simple random sampling")) +
  scale_x_sqrt(limits = c(0, NA), expand = expansion(mult = c(0.01, 0.03)), labels = function(x) sprintf("%.2f", x)) +
  scale_y_continuous(limits = c(-0.6, 0.6), breaks = NULL) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  labs(x = "Mean squared error of the intervention effect estimate (square-root scale)", y = NULL) +
  theme_slide(24)
save_png(p1, "fig_spread_2x4.png", 13, 8.4)

# Figures 2a/2b: 2x4 MSE by psi, one spillover type each (slide-sized redraw of the
# chapter's box-plot figure). Boxes = the 70 random allocations; diamonds = BSS mean.
mse_by_psi <- function(gr, sp) {
  d <- all_alloc %>% filter(grid == gr, spill == sp) %>%
    mutate(rho = factor(rho_lab(Rho), levels = rho_lab(c(0.01, 0))))
  b <- d %>% filter(is_BSS) %>% group_by(rho, Psi) %>% summarise(MSE = mean(MSE), .groups = "drop")
  ggplot(d, aes(x = factor(Psi), y = MSE)) +
    geom_boxplot(aes(fill = "Simple random sampling"), colour = "#4a5058", width = 0.55,
                 outlier.colour = gray, outlier.alpha = 0.6, outlier.size = 2.4) +
    geom_point(data = b, aes(fill = "Block stratified sampling"), shape = 23, size = 6.5, colour = "white", stroke = 1.2) +
    scale_fill_manual(NULL, values = c("Simple random sampling" = light, "Block stratified sampling" = navy),
                      labels = c("Block stratified sampling (mean)", "Simple random sampling (every allocation)")) +
    facet_wrap(~ rho, nrow = 1, scales = "free_y") +
    labs(x = "Spillover effect ψ", y = "MSE of the intervention effect") + theme_slide(20)
}
save_png(mse_by_psi("2x4", spill_labels[["TrtNoSpill"]]), "fig_mse_2x4_controls.png", 13, 6.2)
save_png(mse_by_psi("2x4", spill_labels[["TrtSpill"]]), "fig_mse_2x4_both.png", 13, 6.2)

# Figure 3: the 3x3 and 3x4 grids side by side, every allocation, both spillover types ----
# Boxes = all random allocations' MSE at each psi (the spread is the point: a trial runs
# one allocation); diamonds = each BSS allocation (2 on 3x4, 6 on 3x3). Square-root y
# scale, free per panel, because the random-allocation tails reach about 2.5.
lab_col <- function(grid, Rho) factor(sprintf("%s, ρ = %s", sub("x", "×", grid), ifelse(Rho == 0, "0", "0.01")),
                                      levels = c("3×3, ρ = 0.01", "3×3, ρ = 0", "3×4, ρ = 0.01", "3×4, ρ = 0"))
lab_row <- function(spill) factor(ifelse(spill == spill_labels[1], "Control Clusters Only", "Control & Intervention\nClusters"),
                                  levels = c("Control Clusters Only", "Control & Intervention\nClusters"))
d3 <- all_alloc %>% filter(grid != "2x4") %>% mutate(col = lab_col(grid, Rho), row = lab_row(spill))
set.seed(3)  # horizontal jitter of the BSS diamonds only
p3 <- ggplot(d3, aes(x = factor(Psi), y = MSE)) +
  geom_boxplot(aes(fill = "Simple random sampling"), colour = "#4a5058", width = 0.6,
               outlier.colour = gray, outlier.alpha = 0.5, outlier.size = 1.6) +
  geom_point(data = filter(d3, is_BSS), aes(fill = "Block stratified sampling"), shape = 23, size = 4.2,
             colour = "white", stroke = 0.8, position = position_jitter(width = 0.12, height = 0)) +
  scale_fill_manual(NULL, values = c("Simple random sampling" = light, "Block stratified sampling" = navy),
                    labels = c("Block stratified sampling (each allocation)", "Simple random sampling")) +
  scale_y_sqrt() + scale_x_discrete(labels = c("0.5", "", "0.7", "")) +
  facet_grid(row ~ col, scales = "free_y") +
  labs(x = "Spillover effect ψ", y = "MSE (square-root scale)") +
  theme_slide(25) + theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.x = unit(1.6, "lines"))
save_png(p3, "fig_mse_larger_grids.png", 16, 7)

# Figure 4: where BSS falls among random allocations, every grid and scenario ----
d4 <- rank_tab %>%
  mutate(setting = factor(sprintf("%s\n%s", spill, ifelse(Rho == 0, "ρ = 0", "ρ = 0.01")),
                          levels = rev(sprintf("%s\n%s", rep(spill_labels, each = 2), c("ρ = 0.01", "ρ = 0")))),
         grid = factor(grid, levels = c("2x4", "3x3", "3x4"), labels = c("2×4", "3×3", "3×4")))
p4 <- ggplot(d4, aes(x = pct_SRS_worse, y = setting)) +
  geom_vline(xintercept = 50, colour = "#b9bec4", linetype = "dashed") +
  geom_point(aes(shape = grid, colour = grid, group = interaction(grid, Psi)), size = 4.2, alpha = 0.9,
             position = position_dodge(width = 0.75)) +
  scale_shape_manual("Grid", values = c(16, 17, 15)) +
  scale_colour_manual("Grid", values = c(navy, carolina, "#7a5c00")) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  labs(x = "Random allocations with higher MSE than block stratified sampling (%), one point per ψ", y = NULL) +
  theme_slide(18)
save_png(p4, "fig_bss_rank_all_grids.png", 13, 6.4)

# Figure 5: why a checkerboard makes treatment and spillover collinear ----
# Generic 2x4 rook grid. Spillover indicator (Control Clusters Only): z = 1 for a
# control cell with a treated rook neighbor.
spill_z <- function(trt, nr = 2, nc = 4) {
  g <- expand.grid(r = 1:nr, c = 1:nc); g$x <- trt[cbind(g$r, g$c)]
  g$z <- mapply(function(r, c, x) {
    if (x == 1) return(0L)
    nb <- rbind(c(r - 1, c), c(r + 1, c), c(r, c - 1), c(r, c + 1))
    nb <- nb[nb[, 1] >= 1 & nb[, 1] <= nr & nb[, 2] >= 1 & nb[, 2] <= nc, , drop = FALSE]
    as.integer(any(trt[nb] == 1))
  }, g$r, g$c, g$x)
  g
}
checker <- outer(1:2, 1:4, function(r, c) as.integer((r + c) %% 2 == 0))
blocked <- matrix(c(1, 1, 0, 0, 1, 1, 0, 0), nrow = 2, byrow = TRUE)
d5 <- bind_rows(mutate(spill_z(checker), allocation = "Checkerboard (block stratified)"),
                mutate(spill_z(blocked), allocation = "Treated clusters together (one random allocation)")) %>%
  mutate(cell = case_when(x == 1 ~ "Intervention (x = 1)",
                          z == 1 ~ "Control, exposed to spillover (z = 1)",
                          TRUE ~ "Control, not exposed (z = 0)"))
p5 <- ggplot(d5, aes(x = c, y = -r, fill = cell)) +
  geom_tile(colour = "white", linewidth = 2) +
  geom_text(aes(label = sprintf("x = %d\nz = %d", x, z)), size = 7.5, lineheight = 0.9,
            colour = ifelse(d5$cell == "Intervention (x = 1)", "white", "#1d1f21")) +
  scale_fill_manual(NULL, breaks = c("Intervention (x = 1)", "Control, exposed to spillover (z = 1)",
                                     "Control, not exposed (z = 0)"),
                    values = c("Intervention (x = 1)" = navy, "Control, exposed to spillover (z = 1)" = "#FBAF3D",
                               "Control, not exposed (z = 0)" = light)) +
  facet_wrap(~ allocation, ncol = 2) + coord_equal() +
  theme_void(base_size = 24) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", margin = margin(b = 8)))
save_png(p5, "fig_collinearity_grid.png", 14, 4.6)

# Figure 6: the two designs on each grid (replaces the manuscript's GridsCombined
# panel on the slide: same palette as the other figures, no panel letters or numbers).
# Top: strict block stratified allocation; bottom: one random allocation that puts the
# treated clusters together. Generic row-major grids.
design_tiles <- function(nr, nc, trt, grid_lab, design) {
  g <- expand.grid(r = 1:nr, c = 1:nc); g$id <- (g$r - 1) * nc + g$c
  transform(g, x = as.integer(id %in% trt), grid = grid_lab, design = design)
}
d6 <- bind_rows(
  design_tiles(2, 4, c(1, 3, 6, 8), "2×4 grid", "Block\nstratified"),
  design_tiles(3, 3, c(2, 4, 6, 8), "3×3 grid", "Block\nstratified"),
  design_tiles(3, 4, c(1, 3, 6, 8, 9, 11), "3×4 grid", "Block\nstratified"),
  design_tiles(2, 4, c(1, 2, 5, 6), "2×4 grid", "One random\ndraw"),
  design_tiles(3, 3, c(1, 2, 4, 5), "3×3 grid", "One random\ndraw"),
  design_tiles(3, 4, c(1, 2, 5, 6, 9, 10), "3×4 grid", "One random\ndraw")) %>%
  mutate(arm = ifelse(x == 1, "Intervention", "Control"))
p6 <- ggplot(d6, aes(c, -r, fill = arm)) + geom_tile(colour = "white", linewidth = 2) +
  scale_fill_manual(NULL, values = c(Intervention = navy, Control = light)) +
  facet_grid(design ~ grid, switch = "y") + coord_equal() + theme_void(base_size = 30) +
  theme(legend.position = "bottom", strip.text.x = element_text(face = "bold", margin = margin(b = 6)),
        strip.text.y.left = element_text(face = "bold", angle = 0, hjust = 1, margin = margin(r = 10)))
save_png(p6, "fig_designs.png", 12, 7.4)

# Figure 6b: the same example allocations arranged for the assignment-rules slide:
# one row per grid (2x4, 3x3, 3x4), columns Block Stratified and Random Sampling.
# The slide's table beside it gives the allocation counts.
d6b <- d6 %>%
  mutate(design = factor(ifelse(grepl("^Block", design), "Block Stratified", "Random Sampling"),
                         levels = c("Block Stratified", "Random Sampling")),
         grid = factor(sub(" grid", "", grid), levels = c("2×4", "3×3", "3×4")))
p6b <- ggplot(d6b, aes(c, -r, fill = arm)) + geom_tile(colour = "white", linewidth = 2) +
  scale_fill_manual(NULL, values = c(Intervention = navy, Control = light)) +
  facet_grid(grid ~ design, switch = "y", scales = "free", space = "free") + coord_equal() +
  theme_void(base_size = 26) +
  theme(legend.position = "bottom", panel.spacing = grid::unit(18, "pt"), plot.margin = margin(4, 4, 14, 4),
        strip.text.x = element_text(face = "bold", margin = margin(b = 8)),
        strip.text.y.left = element_text(face = "bold", angle = 0, hjust = 1, margin = margin(r = 12)))
save_png(p6b, "fig_designs_grid_by_rule.png", 8, 7.6)

# Figures 7a/7b: every 3x3 and 3x4 allocation (backup slides) ----
# Slide-sized redraw of the chapter's box-plot figure (review/code/build_tables_figures.R,
# plot_grid()) from the same corrected data: "Random" = all balanced allocations,
# "Block" = the BSS allocations; rows = spillover type, columns = rho.
mse_all_alloc <- function(gr) {
  d <- bind_rows(mutate(filter(all_alloc, grid == gr), Sampling = "Random"),
                 mutate(filter(all_alloc, grid == gr, is_BSS), Sampling = "Block")) %>%
    mutate(Sampling = factor(Sampling, levels = c("Block", "Random")),
           spill = factor(spill, levels = spill_labels),
           rho = factor(sprintf("ρ = %s", ifelse(Rho == 0, "0", "0.01")), levels = c("ρ = 0", "ρ = 0.01")))
  ggplot(d, aes(x = Sampling, y = MSE, fill = factor(Psi))) +
    geom_boxplot(outlier.alpha = 0.3, position = position_dodge(width = 0.75)) +
    scale_fill_manual("Spillover ψ", values = c("#C6DBEF", "#6BAED6", "#2171B5", "#08306B")) +
    facet_grid(spill ~ rho, scales = "free_y") +
    labs(x = "Sampling group", y = "MSE of the intervention effect") +
    theme_slide(20) + theme(strip.text.y = element_text(angle = 0, hjust = 0))
}
save_png(mse_all_alloc("3x3"), "fig_mse_3x3_all.png", 15, 8)
save_png(mse_all_alloc("3x4"), "fig_mse_3x4_all.png", 15, 8)

# Figure 8: simulated subjects on the 2x4 grid ----
# Same scheme as SpatialSim_NC_DOC.Rmd: 160 subjects per dataset at integer
# coordinates drawn uniformly over the 400 x 200 grid of 100 x 100 districts;
# colour = the district each subject falls in.
set.seed(8)
pts <- data.frame(x = sample(0:399, 160, replace = TRUE), y = sample(0:199, 160, replace = TRUE)) %>%
  mutate(district = factor((y %/% 100) * 4 + x %/% 100 + 1))
cells8 <- expand.grid(cx = seq(50, 350, 100), cy = c(50, 150))
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000")
p8 <- ggplot() +
  geom_tile(data = cells8, aes(cx, cy), width = 100, height = 100, fill = "white", colour = "#1d1f21", linewidth = 1) +
  geom_point(data = pts, aes(x, y, colour = district), size = 3.6) +
  scale_colour_manual(values = okabe_ito, guide = "none") + coord_equal() + theme_void()
save_png(p8, "fig_sampled_points.png", 12, 6)

# Schematic figures (formerly inline SVG in the deck) ----
# Generic rook grids; no data. Palette as above, amber = spillover.
amber <- "#FBAF3D"
#' Tile data for an nr x nc grid, cells numbered row by row from the top left.
#' @param nr,nc Rows and columns. @return data.frame with r, c, id, and plot coords px, py.
grid_cells <- function(nr, nc) {
  g <- expand.grid(c = 1:nc, r = 1:nr)
  transform(g, id = (r - 1) * nc + c, px = c, py = -r)
}
#' Binary rook exposure, as in the simulation: a cluster is exposed if a rook
#' neighbour is treated; under "Control Clusters Only" only controls can be exposed.
#' @param g Output of grid_cells() with a 0/1 column x. @param controls_only Logical.
#' @return Integer vector z.
exposure <- function(g, controls_only) {
  vapply(seq_len(nrow(g)), function(i) {
    nb <- abs(g$r - g$r[i]) + abs(g$c - g$c[i]) == 1
    as.integer(any(g$x[nb] == 1) && (!controls_only || g$x[i] == 0))
  }, integer(1))
}
theme_grid <- function(base = 24) {
  theme_void(base_size = base) +
    theme(legend.position = "bottom", legend.key.size = unit(1.6, "lines"),
          strip.text = element_text(face = "bold", margin = margin(b = 8)))
}
arm_fill <- c("Intervention" = navy, "Control" = light)

# 9: a region of nine areas, four treated, arrows from treated into neighbouring controls
g9 <- grid_cells(3, 3) %>% mutate(arm = ifelse(id %in% c(1, 3, 5, 7), "Intervention area", "Control area"))
# One arrow from each treated area into every rook (edge) neighbour that is a
# control, i.e. every route by which binary rook spillover could reach a control.
arrows9 <- do.call(rbind, lapply(which(g9$arm == "Intervention area"), function(i) {
  nb <- which(abs(g9$r - g9$r[i]) + abs(g9$c - g9$c[i]) == 1 & g9$arm == "Control area")
  data.frame(x = g9$px[i], y = g9$py[i], dx = g9$px[nb] - g9$px[i], dy = g9$py[nb] - g9$py[i])
})) %>%
  mutate(x0 = x + 0.25 * dx, y0 = y + 0.25 * dy, x1 = x + 0.8 * dx, y1 = y + 0.8 * dy)
p9 <- ggplot() + geom_tile(data = g9, aes(px, py, fill = arm), colour = "white", linewidth = 3) +
  geom_segment(data = arrows9, aes(x = x0, y = y0, xend = x1, yend = y1, colour = "Possible spillover"),
               linewidth = 2.6, arrow = arrow(type = "closed", length = unit(0.22, "in"))) +
  scale_fill_manual(NULL, values = c("Intervention area" = navy, "Control area" = light),
                    breaks = c("Intervention area", "Control area")) +
  scale_colour_manual(NULL, values = c("Possible spillover" = amber)) +
  coord_equal() + theme_grid(36) + theme(legend.box = "vertical", legend.spacing.y = unit(0.2, "lines")) +
  guides(fill = guide_legend(override.aes = list(colour = NA)))
save_png(p9, "fig_places.png", 8, 9)

# 10a: spatial dependence, outcomes graded smoothly across neighbours, no treatment
dep_shades <- c("#1f4e79", "#2f6aa0", "#5b8fc0", "#8fb5da", "#c3d8ec")
g10a <- grid_cells(3, 3) %>% mutate(shade = dep_shades[r + c - 1])
p10a <- ggplot(g10a, aes(px, py, fill = shade)) + geom_tile(colour = "white", linewidth = 3) +
  scale_fill_identity() + coord_equal() + theme_void()
save_png(p10a, "fig_dependence.png", 6, 6)

# 10b: spillover, a treated centre raises its four rook neighbours
g10b <- grid_cells(3, 3) %>% mutate(shade = case_when(id == 5 ~ navy, id %in% c(2, 4, 6, 8) ~ amber, TRUE ~ light))
arrows10 <- data.frame(dx = c(0, 0, -1, 1), dy = c(1, -1, 0, 0)) %>%
  mutate(x0 = 2 + 0.3 * dx, y0 = -2 + 0.3 * dy, x1 = 2 + 0.78 * dx, y1 = -2 + 0.78 * dy)
p10b <- ggplot() + geom_tile(data = g10b, aes(px, py, fill = shade), colour = "white", linewidth = 3) +
  geom_segment(data = arrows10, aes(x = x0, y = y0, xend = x1, yend = y1), colour = navy,
               linewidth = 2.2, arrow = arrow(type = "closed", length = unit(0.2, "in"))) +
  scale_fill_identity() + coord_equal() + theme_void()
save_png(p10b, "fig_spillover_center.png", 6, 6)

# 11: the two spillover types on a 2x4 grid with the left half treated
g11 <- grid_cells(2, 4) %>% mutate(x = as.integer(c <= 2))
d11 <- bind_rows(mutate(g11, z = exposure(g11, TRUE), type = spill_labels[["TrtNoSpill"]]),
                 mutate(g11, z = exposure(g11, FALSE), type = spill_labels[["TrtSpill"]])) %>%
  mutate(type = factor(type, levels = spill_labels),
         arm = ifelse(x == 1, "Intervention cluster (x = 1)", "Control cluster (x = 0)"))
p11 <- ggplot(d11, aes(px, py)) +
  geom_tile(aes(fill = arm), colour = "white", linewidth = 3) +
  geom_point(data = filter(d11, z == 1), aes(colour = "Exposed to spillover (z = 1)"),
             shape = 21, fill = amber, stroke = 1.2, size = 22) +
  geom_text(data = filter(d11, z == 1), label = "z = 1", size = 5.2, fontface = "bold", colour = navy) +
  scale_fill_manual(NULL, values = c("Intervention cluster (x = 1)" = navy, "Control cluster (x = 0)" = light),
                    breaks = c("Intervention cluster (x = 1)", "Control cluster (x = 0)")) +
  scale_colour_manual(NULL, values = c("Exposed to spillover (z = 1)" = navy),
                      guide = guide_legend(override.aes = list(size = 7))) +
  facet_wrap(~ type, nrow = 1) + coord_equal() + theme_grid(32) + theme(panel.spacing.x = unit(3, "lines")) +
  guides(fill = guide_legend(override.aes = list(colour = NA)))
save_png(p11, "fig_spill_types.png", 14, 5.4)

# 12: row-normalised rook weights, cluster 2 and its neighbours on a 2x4 grid
g12 <- grid_cells(2, 4) %>%
  mutate(role = case_when(id == 2 ~ "Cluster 2", id %in% c(1, 3, 6) ~ "Rook neighbour of cluster 2",
                          TRUE ~ "Other cluster"),
         role = factor(role, levels = c("Cluster 2", "Rook neighbour of cluster 2", "Other cluster")))
p12 <- ggplot(g12, aes(px, py)) + geom_tile(aes(fill = role), colour = "white", linewidth = 3) +
  geom_text(aes(label = id, colour = role == "Cluster 2"), size = 12, fontface = "bold", show.legend = FALSE) +
  scale_fill_manual(NULL, values = c("Cluster 2" = navy, "Rook neighbour of cluster 2" = amber, "Other cluster" = light)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = navy)) +
  coord_equal() + theme_grid(28) + guides(fill = guide_legend(nrow = 2, override.aes = list(colour = NA)))
save_png(p12, "fig_weights_2x4.png", 9, 6)

# 13: buffer-zone design, one treated cluster, a ring of excluded clusters, unexposed controls
g13 <- grid_cells(4, 5) %>%
  mutate(role = case_when(r == 3 & c == 3 ~ "Intervention",
                          r >= 2 & c >= 2 & c <= 4 ~ "Excluded buffer",
                          TRUE ~ "Unexposed control"),
         role = factor(role, levels = c("Intervention", "Excluded buffer", "Unexposed control")))
p13 <- ggplot(g13, aes(px, py, fill = role, colour = role, linetype = role)) +
  geom_tile(width = 0.92, height = 0.92, linewidth = 1.1) +
  scale_fill_manual(NULL, values = c("Intervention" = navy, "Excluded buffer" = "white", "Unexposed control" = light)) +
  scale_colour_manual(NULL, values = c("Intervention" = navy, "Excluded buffer" = "#9aa3ad", "Unexposed control" = light)) +
  scale_linetype_manual(NULL, values = c("Intervention" = "solid", "Excluded buffer" = "dashed", "Unexposed control" = "solid")) +
  coord_equal() + theme_grid(34)
save_png(p13, "fig_buffer_zone.png", 9, 8)

# Prelim exhibit exports ----

# Check the device rather than capabilities("cairo"), which can report Cairo
# available on macOS when its XQuartz libraries are missing.
cairo_probe <- tempfile(fileext = ".pdf")
cairo_ok <- tryCatch({
  suppressWarnings(grDevices::cairo_pdf(cairo_probe))
  if (grDevices::dev.cur() > 1L) {
    grid::grid.newpage()
    grDevices::dev.off()
  }
  file.exists(cairo_probe) && file.info(cairo_probe)$size > 0
}, error = function(e) FALSE)
unlink(cairo_probe)
if (!cairo_ok && !capabilities("aqua")) stop("No Cairo or Quartz PDF device is available.")
if (!cairo_ok) message("Cairo PDF is unavailable. Using the macOS Quartz PDF device.")

#' Export a standalone prelim exhibit from a drawing function.
#' @param stem File basename without extension.
#' @param draw Function that draws on the currently active device.
#' @param w,h Width and height, in inches.
#' @return The PNG path, invisibly.
#' @examples
#' \dontrun{save_prelim("fig_example", function() print(p9), 8, 8)}
save_prelim <- function(stem, draw, w, h) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  if (length(only_files) && !basename(png_path) %in% only_files) return(invisible(png_path))
  if (cairo_ok) {
    grDevices::cairo_pdf(pdf_path, width = w, height = h)
  } else {
    grDevices::quartz(type = "pdf", file = pdf_path, width = w, height = h)
  }
  tryCatch(draw(), finally = grDevices::dev.off())
  ragg::agg_png(png_path, width = w, height = h, units = "in", res = 160, background = "white")
  tryCatch(draw(), finally = grDevices::dev.off())
  files <- c(pdf_path, png_path)
  if (any(!file.exists(files)) || any(file.info(files)$size <= 0)) stop("Missing exhibit: ", stem)
  invisible(png_path)
}

#' Draw a table with headers centered above their columns.
#' @param headers Column labels.
#' @param rows Character matrix storing the table body.
#' @param size Text size in points.
#' @return Invisibly, the result of drawing the grid grobs.
#' @examples
#' \dontrun{draw_prelim_table(c("Grid", "Assignments"), rbind(c("2×4", "70")), 18)}
draw_prelim_table <- function(headers, rows, size) {
  stopifnot(ncol(rows) == length(headers))
  x <- seq(0.15, 0.85, length.out = ncol(rows))
  y <- seq(0.86, 0.18, length.out = nrow(rows) + 1L)
  grid::grid.text(headers, x = x, y = y[1L],
                  gp = grid::gpar(col = navy, fontsize = size, fontface = "bold"))
  for (i in seq_len(nrow(rows))) {
    line_y <- mean(y[c(i, i + 1L)])
    grid::grid.segments(0.04, line_y, 0.96, line_y,
                        gp = grid::gpar(col = light, lwd = if (i == 1L) 2 else 1))
    grid::grid.text(rows[i, ], x = x, y = y[i + 1L],
                    gp = grid::gpar(col = navy, fontsize = size))
  }
}

# I.2: compare the two mechanisms in one saved figure.
background_plot <- patchwork::wrap_plots(p10b, p10a, nrow = 1)
save_prelim("fig_background_mechanisms", function() {
  print(background_plot &
          theme(plot.margin = margin(l = 18, r = 18)))
}, 10.1, 4.7)

# I.6 and B6: count the balanced assignments and the BSS subset.
stopifnot(all(choose(grid_info$clusters, floor(grid_info$clusters / 2)) == grid_info$n_alloc),
          all(lengths(bss_idx)[grid_info$grid] == grid_info$n_bss))
assignment_sizes <- with(grid_info, cbind(sub("x", "×", grid), n_alloc, n_bss))
assignment_headers <- c("Grid", "All assignments", "BSS assignments")
save_prelim("fig_simulation_design", function() {
  grid::grid.newpage()
  draw_prelim_table(assignment_headers, assignment_sizes, 24)
}, 11.8, 4.3)

save_prelim("fig_assignment_sets", function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(x = 0.26, width = 0.5))
  draw_prelim_table(assignment_headers, assignment_sizes, 18)
  grid::popViewport()
  grid::grid.segments(0.54, 0.16, 0.54, 0.84, gp = grid::gpar(col = light))
  grid::grid.text("Rank of [intercept, treatment, exposure]", 0.58, 0.76, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 18, fontface = "bold"))
  grid::grid.text("3   Treatment and exposure identifiable\n2   Exposure equals 1 − treatment\n      when every control is exposed",
                  0.58, 0.51, just = "left", gp = grid::gpar(col = navy, fontsize = 18, lineheight = 1.5))
  grid::grid.text("Model-based inference uses the realized assignment.",
                  0.58, 0.22, just = "left", gp = grid::gpar(col = navy, fontsize = 17))
}, 15, 5.2)

# I.7 and I.8: add SRS means to the existing per-assignment box plots.
# Boxes still show every SRS assignment, including the BSS assignments.
for (regime in names(spill_labels)) {
  means_input <- all_alloc %>%
    filter(grid == "2x4", spill == spill_labels[[regime]]) %>%
    mutate(rho = factor(rho_lab(Rho), levels = rho_lab(c(0.01, 0)))) %>%
    summarise(MSE = mean(MSE), .by = c(rho, Psi))
  stopifnot(nrow(means_input) == 8L, !anyNA(means_input$MSE))
  means_plot <- mse_by_psi("2x4", spill_labels[[regime]]) +
    geom_point(data = means_input, aes(x = factor(Psi), y = MSE, shape = "SRS mean"),
               inherit.aes = FALSE, size = 5, stroke = 1.5, colour = "#9c4b00") +
    scale_shape_manual(NULL, values = c("SRS mean" = 4)) +
    guides(shape = guide_legend(order = 2), fill = guide_legend(order = 1)) +
    theme(legend.position = "bottom")
  stem <- if (regime == "TrtNoSpill") "fig_mse_2x4_controls_means" else "fig_mse_2x4_both_means"
  save_prelim(stem, function() print(means_plot), 13, 6.2)
}

# I.10 and B5: distinguish SRS assignments by whether a control is unexposed.
# For control-only spillover, collinear_CO means every control is exposed.
risk <- all_alloc %>%
  filter(grid == "2x4", spill == spill_labels[["TrtNoSpill"]], Psi == 0.5, Rho == 0.01) %>%
  left_join(select(collin, grid, combo, collinear_CO), by = c("grid", "combo")) %>%
  mutate(exposure_group = ifelse(collinear_CO, "Every control exposed", "At least one unexposed control"))
stopifnot(nrow(risk) == grid_info$n_alloc[grid_info$grid == "2x4"],
          sum(risk$is_BSS) == grid_info$n_bss[grid_info$grid == "2x4"],
          !anyNA(risk$collinear_CO), !risk$collinear_CO[which.max(risk$MSE)])
risk_mean <- mean(risk$MSE)
risk_plot <- ggplot(risk, aes(MSE, 0)) +
  geom_vline(data = data.frame(MSE = risk_mean), aes(xintercept = MSE, linetype = "SRS mean"),
             colour = "#5B6675", linewidth = 1) +
  geom_point(data = filter(risk, !is_BSS), aes(colour = exposure_group),
             position = position_jitter(width = 0, height = 0.18, seed = 10),
             size = 4.2, alpha = 0.82) +
  geom_point(data = filter(risk, is_BSS), aes(shape = "BSS assignments"),
             size = 5.7, fill = navy, colour = navy) +
  scale_x_sqrt(limits = c(0, NA), breaks = c(0, 0.1, 0.25, 0.5, 1, 1.5, 2, 2.5)) +
  scale_y_continuous(limits = c(-0.27, 0.27), breaks = NULL) +
  scale_shape_manual(NULL, values = c("BSS assignments" = 23)) +
  scale_linetype_manual(NULL, values = c("SRS mean" = "dashed")) +
  scale_colour_manual(NULL, values = c("Every control exposed" = "#8A9099",
                                       "At least one unexposed control" = "#0072B2")) +
  labs(x = "MSE of the intervention effect (square-root scale)", y = NULL) +
  theme_slide(21) + theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
                          legend.box = "horizontal", legend.text = element_text(size = 15))
save_prelim("fig_risk_2x4_exposure", function() print(risk_plot), 12.8, 5.1)

# I.12: design choices described in Chapter 2, lines 997–1015.
save_prelim("fig_design_guidance", function() {
  grid::grid.newpage()
  grid::grid.segments(0.035, 0.51, 0.965, 0.51, gp = grid::gpar(col = light, lwd = 2))
  grid::grid.text(c("Spillover mainly into controls", "Spillover into both arms"),
                  0.05, c(0.72, 0.3), just = "left",
                  gp = grid::gpar(col = navy, fontsize = 23, fontface = "bold"))
  grid::grid.text("→", 0.49, c(0.72, 0.3), gp = grid::gpar(col = navy, fontsize = 26))
  grid::grid.text(c("BSS: lower mean error in these\nsimulations with dependence.",
                    "SRS: lower mean error in all\nsimulated settings."),
                  0.54, c(0.72, 0.3), just = "left",
                  gp = grid::gpar(col = navy, fontsize = 22, lineheight = 1.12))
}, 13.8, 4.4)

# 13: buffer-zone design, one treated cluster, excluded edge neighbors, unexposed controls
g13 <- grid_cells(4, 5) %>%
  mutate(role = case_when(r == 3 & c == 3 ~ "Intervention",
                          abs(r - 3) + abs(c - 3) == 1 ~ "Excluded buffer",
                          TRUE ~ "Unexposed control"),
         role = factor(role, levels = c("Intervention", "Excluded buffer", "Unexposed control")))
p13 <- ggplot(g13, aes(px, py, fill = role, colour = role, linetype = role)) +
  geom_tile(width = 0.92, height = 0.92, linewidth = 1.1) +
  scale_fill_manual(NULL, values = c("Intervention" = navy, "Excluded buffer" = "white", "Unexposed control" = light)) +
  scale_colour_manual(NULL, values = c("Intervention" = navy, "Excluded buffer" = "#9aa3ad", "Unexposed control" = light)) +
  scale_linetype_manual(NULL, values = c("Intervention" = "solid", "Excluded buffer" = "dashed", "Unexposed control" = "solid")) +
  coord_equal() + theme_grid(24) + theme(legend.position = "right")
save_prelim("fig_buffer_zone_rook", function() print(p13), 10.8, 6.2)

# B2: mark the author-selected control-only and independence panel.
p33 <- mse_all_alloc("3x3") +
  geom_rect(data = data.frame(spill = factor(spill_labels[["TrtNoSpill"]], levels = spill_labels),
                              rho = factor("ρ = 0", levels = c("ρ = 0", "ρ = 0.01"))),
            aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            colour = "#9c4b00", fill = NA, linewidth = 1.25)
save_prelim("fig_mse_3x3_marked", function() print(p33), 15, 8)

# B7: a five-subject illustration. Each subject has neighbors in the other
# district only. The two districts are rook neighbors, with unequal sizes.
district_id <- c("A", "A", "B", "B", "B")
W_binary <- outer(district_id, district_id, FUN = "!=") * 1L
W_row <- W_binary / rowSums(W_binary)
stopifnot(all(rowSums(W_row) == 1))
weights <- bind_rows(
  transform(as.data.frame(as.table(W_binary), responseName = "w"), matrix = "Generation: binary"),
  transform(as.data.frame(as.table(W_row), responseName = "w"), matrix = "Fitting: row-normalized")
)
weights <- weights %>%
  mutate(matrix = factor(matrix, levels = c("Generation: binary", "Fitting: row-normalized")),
         row = factor(Var1, levels = rev(LETTERS[1:5]), labels = rev(c("A1", "A2", "B1", "B2", "B3"))),
         col = factor(Var2, levels = LETTERS[1:5], labels = c("A1", "A2", "B1", "B2", "B3")),
         label = case_when(w == 0 ~ "0", w == 1 ~ "1", w == 1 / 2 ~ "1/2", TRUE ~ "1/3"))
weights_plot <- ggplot(weights, aes(col, row)) +
  geom_tile(aes(fill = w > 0), colour = "white", linewidth = 1.1) +
  geom_text(aes(label = label), size = 6, colour = navy) +
  scale_fill_manual(values = c(`FALSE` = "#F2F4F6", `TRUE` = "#B6D8F0"), guide = "none") +
  scale_x_discrete(position = "top") +
  facet_wrap(~matrix, nrow = 1) +
  coord_equal() +
  labs(x = "Neighboring subject", y = "Subject") +
  theme_slide(19) + theme(panel.spacing.x = unit(3, "lines"), panel.grid = element_blank())
save_prelim("fig_weight_matrices", function() print(weights_plot), 12, 5.9)

# B10: reuse the published exhibit and label its three panels.
neighbor_image <- png::readPNG(file.path(out_dir, "RookQueen2ndContiguityColored.png"))
save_prelim("fig_neighbor_definitions", function() {
  grid::grid.newpage()
  grid::grid.raster(neighbor_image, y = 0.55, width = 0.97, height = 0.79, interpolate = TRUE)
  grid::grid.text(c("Edge", "Edge or corner", "Distance-based"),
                  c(0.16, 0.48, 0.83), 0.075,
                  gp = grid::gpar(col = navy, fontsize = 20, fontface = "bold"))
}, 13, 5.8)

# B13: Chapter 2, lines 1208–1213 and 1273–1277.
save_prelim("fig_spillover_dependence_parameters", function() {
  grid::grid.newpage()
  grid::grid.segments(0.5, 0.17, 0.5, 0.85, gp = grid::gpar(col = light, lwd = 2))
  grid::grid.text(c("ψ", "ρ"), c(0.25, 0.75), 0.71,
                  gp = grid::gpar(col = navy, fontsize = 56, fontface = "bold"))
  grid::grid.text(c("Spillover from treated neighbors", "Dependence among neighboring outcomes"),
                  c(0.25, 0.75), 0.39, gp = grid::gpar(col = navy, fontsize = 21))
}, 12, 4.8)

# B14: Chapter 2 result tables, with unscaled SD of the assignment-level MSE.
# Each column group is one grid. Each row carries one spillover, ρ and ψ setting.
table_grids <- as.character(grid_info$grid)
stopifnot(all(table(summary_tab$grid) == 16L))
save_prelim("fig_full_results", function() {
  grid::grid.newpage()
  grid::grid.text("Control only", 0.08, 0.74, gp = grid::gpar(col = navy, fontsize = 13))
  grid::grid.text("Both arms", 0.08, 0.34, gp = grid::gpar(col = navy, fontsize = 13))
  iy <- seq(0.90, 0.14, length.out = 18L)
  for (i in seq_along(table_grids)) {
    g <- table_grids[i]
    d <- summary_tab %>% filter(grid == g) %>%
      arrange(spill != spill_labels[["TrtNoSpill"]], desc(Rho), Psi)
    values <- as.matrix(d[c("SRS_MSE", "SRS_SD", "SRS_bias", "BSS_MSE", "BSS_SD", "BSS_bias")])
    stopifnot(!anyNA(values))
    # Layout: scenario labels at left, comparable metrics aligned within each grid.
    if (i == 1L) {
      grid::grid.text(c("ρ", "ψ"), c(0.13, 0.17), iy[2L], gp = grid::gpar(col = navy, fontsize = 11))
      grid::grid.text(ifelse(d$Rho == 0, "0", "0.01"), 0.13, iy[3:18],
                      gp = grid::gpar(col = navy, fontsize = 10))
      grid::grid.text(sprintf("%.1f", d$Psi), 0.17, iy[3:18], gp = grid::gpar(col = navy, fontsize = 10))
    }
    hit_x <- seq(0.205 + 0.26 * (i - 1L), 0.43 + 0.26 * (i - 1L), length.out = 6L)
    grid::grid.text(sub("x", "×", g), mean(hit_x), 0.975,
                    gp = grid::gpar(col = navy, fontsize = 16, fontface = "bold"))
    grid::grid.text(c("SRS", "BSS"), c(mean(hit_x[1:3]), mean(hit_x[4:6])), iy[1L],
                    gp = grid::gpar(col = navy, fontsize = 12, fontface = "bold"))
    grid::grid.text(rep(c("MSE", "SD", "Bias"), 2), hit_x, iy[2L],
                    gp = grid::gpar(col = navy, fontsize = 10))
    for (j in seq_len(nrow(values))) {
      best_col <- if (d$BSS_MSE[j] < d$SRS_MSE[j]) 4L else 1L
      grid::grid.rect(x = hit_x[best_col], y = iy[j + 2L], width = 0.041, height = 0.038,
                      gp = grid::gpar(col = NA, fill = "#DDECF7"))
      grid::grid.text(sprintf("%.3f", values[j, ]), hit_x, iy[j + 2L],
                      gp = grid::gpar(col = navy, fontsize = 10))
    }
  }
  for (r in c(2L, 6L, 10L, 14L)) {
    y <- mean(iy[c(r, r + 1L)])
    grid::grid.segments(0.03, y, 0.975, y, gp = grid::gpar(col = light))
  }
  grid::grid.text("Shading marks the lower MSE. SD is across assignments.", 0.5, 0.047,
                  gp = grid::gpar(col = navy, fontsize = 12))
}, 15.8, 7.3)

# B15: saved description of the algorithm, Chapter 2, lines 639–668.
algorithm <- c(
  "Choose the grid, spillover regime, spillover effect and spatial dependence.",
  "Enumerate balanced assignments and identify the BSS subset.",
  "Generate outcomes for each replication and fit the spatial lag model.",
  "Record the spillover estimate where the assignment identifies it.",
  "Compute the treatment estimate’s bias, variance and MSE by assignment.",
  "Summarize MSE and bias across assignments for each design."
)
save_prelim("fig_simulation_algorithm", function() {
  grid::grid.newpage()
  y <- seq(0.90, 0.10, length.out = length(algorithm))
  grid::grid.text(seq_along(algorithm), 0.085, y,
                  gp = grid::gpar(col = navy, fontsize = 24, fontface = "bold"))
  grid::grid.text(algorithm, 0.14, y, just = "left",
                  gp = grid::gpar(col = navy, fontsize = 20))
}, 12, 5.8)

if (prelim_only) {
  cat("Wrote paired PDF and PNG prelim exhibits to", out_dir, "\n")
  quit(save = "no")
}

# North Carolina maps ----
# County shapes: US Census cartographic boundaries (tigris, cached), 2023 vintage.
# County -> Division of Community Supervision district: data/NC_County_Assignments.csv,
# the county file behind the paper's maps (read off the DAC district map). County -> LME/MCO:
# data/NC_LME_MCO_Counties_2025.csv, from the NCDHHS LME/MCO directory as archived
# 2025-05-31 (four LME/MCOs, before the Vaya-Partners merger). See data/README.md.
suppressMessages({library(sf); library(tigris)})
options(tigris_use_cache = TRUE)
dcs <- read.csv("data/NC_County_Assignments.csv", colClasses = "character") %>%
  transmute(county = trimws(County), district = trimws(District), division = trimws(Division))
nc <- counties(state = "NC", cb = TRUE, year = 2023, progress_bar = FALSE) %>%
  select(county = NAME, geometry) %>%
  left_join(dcs, by = "county") %>%
  left_join(read.csv("data/NC_LME_MCO_Counties_2025.csv"), by = "county")
stopifnot(nrow(nc) == 100, !anyNA(nc$district), !anyNA(nc$lme_mco))
districts <- nc %>% group_by(division, district) %>% summarise(geometry = st_union(geometry), .groups = "drop")
divisions <- nc %>% group_by(division) %>% summarise(geometry = st_union(geometry), .groups = "drop")
lab_pt <- function(x) cbind(st_drop_geometry(x), st_coordinates(suppressWarnings(st_point_on_surface(x))))

# 14: districts coloured by judicial division (redraw of the manuscript's DCS map)
p14 <- ggplot() + geom_sf(data = divisions, aes(fill = factor(division)), colour = NA) +
  geom_sf(data = districts, fill = NA, colour = "black", linewidth = 0.6) +
  geom_text(data = lab_pt(districts), aes(X, Y, label = district), size = 6, fontface = "bold") +
  scale_fill_manual("Judicial division", values = c("1" = "#ffeb3b", "2" = "#e53935", "3" = "#43a047", "4" = "#1e88e5")) +
  theme_void(base_size = 22) + theme(legend.position = "bottom")
save_png(p14, "fig_nc_dcs_districts.png", 14, 6.2)

# 15: counties coloured by LME/MCO (redraw of the manuscript's MCO map)
p15 <- ggplot(nc) + geom_sf(aes(fill = lme_mco), colour = "#6b7178", linewidth = 0.25) +
  geom_text(data = lab_pt(nc), aes(X, Y, label = county), size = 2.6, colour = "#1d1f21") +
  scale_fill_manual("LME/MCO", values = c("Alliance Health" = "#D9A8D2", "Partners Health Management" = "#7FA6CE",
                                          "Trillium Health Resources" = "#BFE0B1", "Vaya Health" = "#C9E3F3")) +
  theme_void(base_size = 22) + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 2))
save_png(p15, "fig_nc_mco.png", 14, 6.6)

# 14b / 15b: the same two maps at slide-6 size (half the slide width each), without
# county names and with larger legend text so both stay readable side by side.
p14b <- p14 + geom_blank() + theme(legend.text = element_text(size = 22), legend.title = element_text(size = 22))
save_png(p14b, "fig_nc_dcs_districts_half.png", 9, 5.2)
p15b <- ggplot(nc) + geom_sf(aes(fill = lme_mco), colour = "#6b7178", linewidth = 0.25) +
  scale_fill_manual("Managed care", values = c("Alliance Health" = "#D9A8D2", "Partners Health Management" = "#7FA6CE",
                                          "Trillium Health Resources" = "#BFE0B1", "Vaya Health" = "#C9E3F3"),
                    labels = c("Alliance", "Partners", "Trillium", "Vaya")) +
  theme_void(base_size = 22) + theme(legend.position = "bottom") + guides(fill = guide_legend(nrow = 1))
save_png(p15b, "fig_nc_mco_half.png", 9, 5.2)

# 16: the example best-effort BSS allocation of the 31 districts (manuscript figure).
# Treated districts as hard-coded in code/NCTrtMaps.Rmd (treatment_districts_list).
treated16 <- c("1", "3", "4", "7", "10", "12", "13", "15", "19A", "19B", "21", "23", "24", "27", "30")
d16 <- districts %>% mutate(arm = ifelse(district %in% treated16, "Intervention", "Control"))
div_lab <- lab_pt(divisions) %>% mutate(label = paste("Division", division))
p16 <- ggplot() + geom_sf(data = d16, aes(fill = arm), colour = "gray60", linewidth = 0.3) +
  geom_sf(data = divisions, fill = NA, colour = "gray20", linewidth = 1.4) +
  geom_text(data = lab_pt(d16), aes(X, Y, label = district), colour = "white", size = 5.5, fontface = "bold") +
  geom_label(data = div_lab, aes(X, Y, label = label), nudge_y = 0.32, size = 6, fontface = "bold.italic",
             fill = "white", colour = "gray20", linewidth = 0) +
  scale_fill_manual("Treatment assignment", values = c("Intervention" = "red3", "Control" = "dodgerblue3"),
                    breaks = c("Intervention", "Control")) +
  theme_void(base_size = 22) + theme(legend.position = "bottom")
save_png(p16, "fig_nc_bss_assignment.png", 14, 6.4)

cat("Wrote 19 figures and bss_rank_among_srs.csv to", out_dir, "\n")
