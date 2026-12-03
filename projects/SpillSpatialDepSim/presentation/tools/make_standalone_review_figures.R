# ============================================================
# Script: make_standalone_review_figures.R
# Purpose: Build revised slide exhibits from saved simulation results and boundaries.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: dplyr, ggplot2, ragg, sf, tigris
# ============================================================
# Run from the SpillSpatialDepSim project directory.
# To rebuild only named figures (stems without the standalone_ prefix):
#   Rscript presentation/tools/make_standalone_review_figures.R --only=neighbors,spillover_regimes

suppressPackageStartupMessages(library(ggplot2))
source("presentation/tools/load_results.R")

out <- "presentation/figures"
only_arg <- grep("^--only=", commandArgs(trailingOnly = TRUE), value = TRUE)
only_names <- if (length(only_arg)) strsplit(sub("^--only=", "", only_arg), ",")[[1]] else character(0)
navy <- "#13294B"
blue <- "#2875A5"
amber <- "#E8A33C"
gray <- "#DFE5EB"
regimes <- c("Controls only", "Both arms")
theme_set(theme_minimal(base_size = 19) +
            theme(legend.position = "bottom", panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold")))

#' Save a standalone figure at slide resolution.
#' @param plot A ggplot object.
#' @param name Output stem, without the standalone_ prefix or file extension.
#' @param width,height Figure size in inches.
#' @return Output path, invisibly.
#' @examples
#' \dontrun{save_slide_plot(last_plot(), "example", 13, 6)}
save_slide_plot <- function(plot, name, width, height) {
  path <- file.path(out, paste0("standalone_", name, ".png"))
  if (length(only_names) && !name %in% only_names) return(invisible(path))
  ggsave(path, plot, width = width, height = height, dpi = 150,
         bg = "white", device = ragg::agg_png)
  stopifnot(file.size(path) > 0)
  invisible(path)
}

# Neighbor definitions and exposure patterns ----
neighbours <- expand.grid(column = -2:2, row = -2:2,
                          panel = c("Rook (edge)", "Queen (edge & vertex)", "Distance-based (fixed radius)"))
neighbours$panel <- factor(neighbours$panel, levels = unique(neighbours$panel))
x <- abs(neighbours$column)
y <- abs(neighbours$row)
adjacent <- (neighbours$panel == "Rook (edge)" & x + y == 1) |
  (neighbours$panel == "Queen (edge & vertex)" & pmax(x, y) == 1) |
  (neighbours$panel == "Distance-based (fixed radius)" & x^2 + y^2 <= 4)
neighbours$type <- factor(ifelse(x + y == 0, "Reference", ifelse(adjacent, "Neighbor", "Other cluster")),
                          levels = c("Reference", "Neighbor", "Other cluster"))
nb_plot <- ggplot(neighbours, aes(column, row, fill = type)) +
  geom_tile(colour = "white", linewidth = 1.4) +
  facet_wrap(vars(panel), nrow = 1) + coord_equal() +
  scale_fill_manual(NULL, values = c("Reference" = navy, Neighbor = amber, "Other cluster" = gray)) +
  theme_void(base_size = 23) +
  theme(legend.position = "bottom", panel.spacing = grid::unit(20, "pt"),
        strip.text = element_text(margin = margin(t = 6, b = 14)),
        plot.margin = margin(8, 8, 8, 8))
save_slide_plot(nb_plot, "neighbors", 13, 5.4)

exposure <- expand.grid(column = 1:4, row = 1:2, regime = regimes)
exposure$regime <- factor(exposure$regime, levels = regimes)
exposure$arm <- ifelse((exposure$row == 1 & exposure$column %in% c(1, 2, 4)) |
                       (exposure$row == 2 & exposure$column == 1), "Treated", "Control")
treated_neighbour <- vapply(seq_len(nrow(exposure)), function(i) {
  distance <- abs(exposure$column - exposure$column[i]) + abs(exposure$row - exposure$row[i])
  any(distance == 1 & exposure$regime == exposure$regime[i] & exposure$arm == "Treated")
}, logical(1))
exposure$z <- treated_neighbour & (exposure$arm == "Control" | exposure$regime == "Both arms")
stopifnot(all(table(exposure$regime, exposure$arm) == 4L),
          sum(exposure$z[exposure$regime == "Controls only"]) == 3L,
          sum(exposure$z[exposure$regime == "Both arms"]) == 6L)
xp <- ggplot(exposure, aes(column, -row)) +
  geom_tile(aes(fill = arm), colour = "white", linewidth = 2.3) +
  geom_point(data = subset(exposure, z), aes(shape = "Exposed"), size = 10, fill = amber, colour = navy) +
  facet_wrap(vars(regime), nrow = 1) + coord_equal() +
  scale_fill_manual(NULL, values = c(Treated = navy, Control = gray)) +
  scale_shape_manual(NULL, values = c(Exposed = 21)) +
  guides(fill = guide_legend(order = 1, override.aes = list(shape = NA)),
         shape = guide_legend(order = 2)) +
  theme_void(base_size = 23) +
  theme(legend.position = "bottom", panel.spacing = grid::unit(22, "pt"),
        legend.key.size = grid::unit(1.5, "lines"),
        strip.text = element_text(margin = margin(t = 6, b = 14)),
        plot.margin = margin(8, 8, 8, 8))
save_slide_plot(xp, "spillover_regimes", 13, 4.8)

# Assignment distributions ----
# Match the result exhibits' slide regions, using the same scale for annotations
# in both MSE panels and the one-assignment scatter.
result_text <- theme(axis.text = element_text(size = 26),
                     axis.title = element_text(size = 27),
                     strip.text = element_text(size = 27, face = "bold"),
                     legend.text = element_text(size = 26))
d <- all_alloc %>%
  mutate(regime = factor(spill, levels = spill_labels, labels = regimes),
         dependence = factor(Rho, levels = c(.01, 0), labels = c("Spatial dependence (ρ = 0.01)", "No spatial dependence (ρ = 0)")))
stopifnot(!anyNA(d[c("regime", "dependence", "MSE")]))
for (regime_name in regimes) {
  sample <- subset(d, grid == "2x4" & regime == regime_name)
  means <- sample %>% summarise(SRS = mean(MSE), BSS = mean(MSE[is_BSS]), .by = c(Psi, dependence))
  stopifnot(nrow(means) == 8L)
  # Colour: SRS assignment distribution in light blue, BSS mean as a navy diamond,
  # SRS mean as an amber cross, so the two design means stand apart from the boxes.
  plot <- ggplot(sample, aes(factor(Psi), MSE)) +
    geom_boxplot(fill = "#BFDDF1", colour = blue, outlier.colour = blue, outlier.alpha = 0.55) +
    geom_point(data = means, aes(y = SRS, shape = "SRS mean"), colour = "#C77700", size = 6, stroke = 1.8) +
    geom_point(data = means, aes(y = BSS, shape = "BSS mean"), colour = navy, size = 6) +
    facet_wrap(vars(dependence), scales = "free_y") +
    scale_shape_manual(NULL, values = c("BSS mean" = 18, "SRS mean" = 4)) +
    labs(x = "Spillover effect ψ", y = "MSE (treatment estimate)") +
    result_text
  save_slide_plot(plot, if (regime_name == regimes[1]) "mse_controls" else "mse_both", 18, 6.5)
}

large <- subset(d, grid != "2x4")
large$panel <- factor(paste(sub("x", "×", large$grid), ifelse(large$Rho == 0, "ρ = 0", "ρ = 0.01")),
                      levels = c("3×3 ρ = 0.01", "3×3 ρ = 0", "3×4 ρ = 0.01", "3×4 ρ = 0"))
# Colour the SRS boxes by the spatial dependence setting (blue with, amber without) and draw
# each BSS assignment as a navy diamond with a white outline so it stands out from the boxes.
dep_cols <- c("Spatial dependence (ρ = 0.01)" = "#BFDDF1", "No spatial dependence (ρ = 0)" = "#F6DDB0")
dep_edge <- c("Spatial dependence (ρ = 0.01)" = blue, "No spatial dependence (ρ = 0)" = "#9C6A00")
large_plot <- ggplot(large, aes(factor(Psi), MSE)) +
  geom_boxplot(aes(fill = dependence, colour = dependence), outlier.alpha = 0.35, linewidth = 0.6) +
  geom_point(data = subset(large, is_BSS), aes(shape = "BSS assignment"), size = 4.2,
             fill = navy, colour = "white", stroke = 0.9,
             position = position_jitter(width = 0.1, height = 0, seed = 3)) +
  facet_grid(regime ~ panel, scales = "free_y") +
  scale_fill_manual(NULL, values = dep_cols) +
  scale_colour_manual(NULL, values = dep_edge, guide = "none") +
  scale_shape_manual(NULL, values = c("BSS assignment" = 23)) +
  scale_y_sqrt() +
  guides(fill = guide_legend(order = 1, override.aes = list(shape = NA)),
         shape = guide_legend(order = 2)) +
  labs(x = "Spillover effect ψ", y = "MSE (square-root scale)") +
  theme(axis.text = element_text(size = 20), axis.title = element_text(size = 22),
        strip.text = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20),
        panel.spacing = grid::unit(12, "pt"))
save_slide_plot(large_plot, "mse_larger_grids", 15, 6.5)

rank <- rank_tab %>%
  mutate(regime = factor(spill, levels = spill_labels, labels = regimes),
         dependence = factor(Rho, levels = c(0, .01), labels = c("ρ = 0", "ρ = 0.01")),
         grid = sub("x", "×", grid))
rank_plot <- ggplot(rank, aes(pct_SRS_worse, dependence, colour = grid,
                              shape = grid, group = interaction(grid, Psi))) +
  geom_vline(aes(xintercept = 50, linetype = "Median of SRS assignments"),
             colour = "grey45", linewidth = 1) +
  geom_point(size = 4.6, position = position_dodge(width = 0.65)) +
  facet_wrap(vars(regime), nrow = 1) +
  scale_colour_manual(values = c(navy, blue, "#9C4B00")) +
  scale_linetype_manual(NULL, values = c("Median of SRS assignments" = "dashed")) +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 100)) +
  labs(x = "SRS assignments with higher error than the BSS mean (%)", y = NULL,
       shape = "Grid", colour = "Grid") +
  # Each regime is boxed as its own panel with a wide gap, so the two horizontal axes
  # read as separate scales rather than one continuous axis.
  theme(panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.9),
        panel.background = element_rect(fill = "#F6F8FB", colour = NA),
        panel.spacing = grid::unit(46, "pt"),
        axis.text = element_text(size = 20), axis.title = element_text(size = 22),
        strip.text = element_text(size = 22, face = "bold"),
        legend.text = element_text(size = 20), legend.title = element_text(size = 20),
        legend.box = "horizontal")
save_slide_plot(rank_plot, "bss_rank", 13, 5.6)

for (grid_name in c("3x3", "3x4")) {
  sample <- subset(d, grid == grid_name)
  sample <- bind_rows(transform(sample, design = "SRS"),
                      transform(subset(sample, is_BSS), design = "BSS"))
  plot <- ggplot(sample, aes(design, MSE, fill = factor(Psi))) +
    geom_boxplot(outlier.alpha = 0.35) +
    facet_grid(regime ~ dependence, scales = "free_y") +
    scale_fill_manual(values = c("#C6DBEF", "#6BAED6", "#2171B5", "#08306B")) +
    labs(x = "Assignment rule", y = "MSE of the treatment estimate", fill = "Spillover ψ")
  save_slide_plot(plot, paste0("mse_", grid_name), 13, 6.5)
}

# With no dependence the rectangular BSS assignments are in the high-error group.
risk <- subset(d, grid == "2x4" & regime == regimes[1] & Psi == 0.5 & Rho == 0) %>%
  left_join(select(collin, grid, combo, collinear_CO), by = c("grid", "combo")) %>%
  mutate(exposed = ifelse(collinear_CO, "Every control exposed", "At least one unexposed control"))
stopifnot(nrow(risk) == 70L, !anyNA(risk$collinear_CO),
          sum(risk$collinear_CO) == 48L,
          all(risk$collinear_CO[risk$is_BSS]),
          max(risk$MSE[risk$is_BSS]) == max(risk$MSE))
risk_plot <- ggplot(risk, aes(MSE, 0)) +
  geom_vline(xintercept = mean(risk$MSE), colour = "grey45", linetype = "dashed") +
  geom_point(aes(colour = exposed), size = 3.8, alpha = 0.8,
             position = position_jitter(width = 0, height = 0.14, seed = 3)) +
  geom_point(data = subset(risk, is_BSS), aes(shape = "BSS assignments"), size = 5, colour = navy) +
  scale_y_continuous(breaks = NULL, limits = c(-0.3, 0.3)) +
  scale_x_sqrt() +
  scale_colour_manual(NULL, values = c("Every control exposed" = "#87919A",
                                       "At least one unexposed control" = blue)) +
  scale_shape_manual(NULL, values = c("BSS assignments" = 18)) +
  labs(x = "MSE of the treatment estimate (square-root scale)", y = NULL) +
  theme(panel.grid.major.y = element_blank())
save_slide_plot(risk_plot, "risk_independent", 13, 5.6)

# Assignment errors with dependence ----
# Reuse the same saved 2×4 scenario and square-root scale as the shared figure.
risk_dep <- subset(d, grid == "2x4" & regime == regimes[1] & Psi == 0.5 & Rho == 0.01) %>%
  left_join(select(collin, grid, combo, collinear_CO), by = c("grid", "combo")) %>%
  mutate(exposed = ifelse(collinear_CO, "Every control exposed", "At least one unexposed control"))
stopifnot(nrow(risk_dep) == grid_info$n_alloc[grid_info$grid == "2x4"],
          !anyDuplicated(risk_dep$combo), !anyNA(risk_dep$collinear_CO),
          sum(risk_dep$is_BSS) == grid_info$n_bss[grid_info$grid == "2x4"],
          all(risk_dep$collinear_CO[risk_dep$is_BSS]),
          !risk_dep$collinear_CO[which.max(risk_dep$MSE)])
risk_dep_plot <- ggplot(risk_dep, aes(MSE, 0)) +
  geom_vline(data = data.frame(MSE = mean(risk_dep$MSE)),
             aes(xintercept = MSE, linetype = "SRS mean"),
             colour = "#5B6675", linewidth = 1) +
  geom_point(data = subset(risk_dep, !is_BSS), aes(colour = exposed),
             position = position_jitter(width = 0, height = 0.18, seed = 10),
             size = 4.2, alpha = 0.82) +
  geom_point(data = subset(risk_dep, is_BSS), aes(shape = "BSS assignments"),
             size = 5.7, fill = navy, colour = navy) +
  scale_x_sqrt(limits = c(0, NA), breaks = c(0, 0.1, 0.25, 0.5, 1, 1.5, 2, 2.5)) +
  scale_y_continuous(limits = c(-0.27, 0.27), breaks = NULL) +
  scale_shape_manual(NULL, values = c("BSS assignments" = 23)) +
  scale_linetype_manual(NULL, values = c("SRS mean" = "dashed")) +
  scale_colour_manual(NULL, values = c("Every control exposed" = "#8A9099",
                                       "At least one unexposed control" = "#0072B2")) +
  labs(x = "MSE - Intervention Effect (square-root scale)", y = NULL) +
  result_text +
  theme(panel.grid.major.y = element_blank(), legend.box = "horizontal")
save_slide_plot(risk_dep_plot, "risk_dependence", 18, 6.6)

# Neighbor-weight illustration. The same two districts and five subjects are
# used as in the weight schematic for the conference and prelim decks.
district <- c("A", "A", "B", "B", "B")
binary <- outer(district, district, "!=") * 1L
normalized <- binary / rowSums(binary)
stopifnot(all(rowSums(normalized) == 1))
weights <- bind_rows(
  transform(as.data.frame(as.table(binary)), panel = "Generation: binary"),
  transform(as.data.frame(as.table(normalized)), panel = "Fitting: row-normalized")
)
subjects <- c("A1", "A2", "B1", "B2", "B3")
weights$panel <- factor(weights$panel, levels = c("Generation: binary", "Fitting: row-normalized"))
weights$subject <- factor(weights$Var1, levels = rev(LETTERS[1:5]), labels = rev(subjects))
weights$neighbor <- factor(weights$Var2, levels = LETTERS[1:5], labels = subjects)
weights$label <- c("0", "1", "½", "⅓")[match(weights$Freq, c(0, 1, 1/2, 1/3))]
stopifnot(!anyNA(weights$label))
weight_plot <- ggplot(weights, aes(neighbor, subject, fill = Freq > 0)) +
  geom_tile(colour = "white", linewidth = 1.1) +
  geom_text(aes(label = label), size = 7, colour = navy) +
  facet_wrap(vars(panel), nrow = 1) + coord_equal() +
  scale_fill_manual(values = c("#F2F4F6", "#B6D8F0"), guide = "none") +
  labs(x = "Neighboring subject", y = "Subject") +
  theme(panel.grid = element_blank())
save_slide_plot(weight_plot, "weight_matrices", 12, 5.9)

# Map uses the same TIGRIS boundaries and district assignment as make_figures.R.
# Place division headings above the district labels.
options(tigris_use_cache = TRUE)
county_keys <- read.csv("data/NC_County_Assignments.csv", colClasses = "character") %>%
  transmute(county = trimws(County), district = trimws(District), division = trimws(Division))
nc <- tigris::counties(state = "NC", cb = TRUE, year = 2023, progress_bar = FALSE) %>%
  select(county = NAME, geometry) %>% left_join(county_keys, by = "county")
stopifnot(nrow(nc) == 100L, !anyNA(nc$district), !anyNA(nc$division))
districts <- nc %>% group_by(division, district) %>% summarise(geometry = sf::st_union(geometry), .groups = "drop")
divisions <- nc %>% group_by(division) %>% summarise(geometry = sf::st_union(geometry), .groups = "drop")
treated <- c("1","3","4","7","10","12","13","15","19A","19B","21","23","24","27","30")
stopifnot(nrow(districts) == 31L, all(treated %in% districts$district))
districts$arm <- ifelse(districts$district %in% treated, "Intervention", "Control")
labels <- cbind(sf::st_drop_geometry(districts),
                sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(districts))))
anchors <- cbind(sf::st_drop_geometry(divisions),
                 sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(divisions))))
anchors$label_y <- max(sf::st_bbox(nc)[["ymax"]]) + 0.38
map <- ggplot() +
  geom_sf(data = districts, aes(fill = arm), colour = "grey55", linewidth = 0.25) +
  geom_sf(data = divisions, fill = NA, colour = "#F0D9A8", linewidth = 1.0) +
  geom_text(data = labels, aes(X, Y, label = district, colour = arm), size = 5.6, fontface = "bold",
            show.legend = FALSE) +
  geom_segment(data = anchors, aes(x = X, xend = X, y = label_y - 0.1, yend = label_y - 0.29),
               linewidth = .5, colour = navy) +
  geom_text(data = anchors, aes(X, label_y, label = paste("Division", division)), size = 6.4,
            fontface = "bold", colour = navy) +
  scale_fill_manual("Treatment assignment", values = c(Intervention = navy, Control = "#A9D1EE")) +
  scale_colour_manual(values = c(Intervention = "white", Control = navy)) +
  theme_void(base_size = 22) + theme(legend.position = "bottom", plot.margin = margin(4, 4, 12, 4))
save_slide_plot(map, "nc_bss_map", 14, 6.1)
