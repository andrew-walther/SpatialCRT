# ============================================================
# Script: deck_nc_planning_map.R
# Purpose: Slide-sized version of the North Carolina planning map (pooled rates, fixed
#          saturation regions, yearly rates) with larger text, for the standalone talk.
# Author: Andrew Walther
# Created: 2026-12-01
# Dependencies: ggplot2, sf, grid, ragg
# ============================================================
# Run from the project root:  Rscript presentation/tools/deck_nc_planning_map.R
#
# Same inputs and joins as the planning-map block of code/20_manuscript_figure_revision.R
# (observed_cluster_inputs.csv, frozen_partitions.csv, setup.rds); only the layout and
# text size differ. Nothing is simulated. Output is drawn at 100 pixels per inch so a
# 15 pt label is about 21 px on the 1920 x 1080 slide.

library(ggplot2)

app_root <- "application/results/real_sud_rev_20261002"
OUT <- "presentation/figures/nc_planning_map_deck.png"

setup <- readRDS(file.path(app_root, "setup.rds"))
observed_all <- read.csv(file.path(app_root, "exhibits/observed_cluster_inputs.csv"))
observed <- observed_all[observed_all$period == "2018-2021", ]    # pooled: deaths / person-years
partition <- read.csv(file.path(app_root, "frozen_partitions.csv"))
g <- sf::st_simplify(setup$clusters, dTolerance = 250)            # display only
stopifnot(nrow(g) == 58, !anyDuplicated(g$Primary_College),
          setequal(g$Primary_College, observed$Primary_College),
          setequal(g$Primary_College, partition$Primary_College))
g$Rate <- observed$rate_per_100k[match(g$Primary_College, observed$Primary_College)]
g$Region <- factor(partition$Region[match(g$Primary_College, partition$Primary_College)])
stopifnot(all(g$Region == setup$regions), all(is.finite(g$Rate)))

yearly <- observed_all[observed_all$period %in% as.character(2018:2021), ]
stopifnot(nrow(yearly) == 4 * 58, all(is.finite(yearly$rate_per_100k)))
rate_limits <- range(c(g$Rate, yearly$rate_per_100k))             # one scale for panels A and C
rate_scale <- scale_fill_viridis_c(name = "SUD per 100,000", option = "C", limits = rate_limits)

map_theme <- theme_void(base_size = 17) + theme(
  legend.position = "bottom", legend.key.height = grid::unit(4, "mm"),
  legend.key.width = grid::unit(12, "mm"), legend.title = element_text(size = 17),
  legend.text = element_text(size = 16),
  plot.title = element_text(size = 19, face = "bold", hjust = 0,
                          margin = margin(b = 8)),
  plot.margin = margin(2, 2, 2, 2))

rates <- ggplot(g) + geom_sf(aes(fill = Rate), color = "white", linewidth = 0.15) +
  rate_scale + labs(title = "A. Pooled SUD rates, 2018–2021") + map_theme
regions <- ggplot(g) + geom_sf(aes(fill = Region), color = "white", linewidth = 0.15) +
  scale_fill_manual(values = c("#0072B2", "#E69F00", "#009E73", "#CC79A7"), name = "Region") +
  labs(title = "B. Fixed saturation regions") + map_theme
gy <- do.call(rbind, lapply(as.character(2018:2021), function(y) {
  o <- yearly[yearly$period == y, ]
  stopifnot(setequal(o$Primary_College, g$Primary_College))
  gg <- g[, "Primary_College"]
  gg$Rate <- o$rate_per_100k[match(gg$Primary_College, o$Primary_College)]
  gg$Year <- y
  gg
}))
annual_maps <- ggplot(gy) + geom_sf(aes(fill = Rate), color = "white", linewidth = 0.1) +
  facet_wrap(~Year, nrow = 1) + rate_scale +
  labs(title = "C. SUD rates by year") + map_theme +
  theme(legend.position = "none", strip.text = element_text(size = 17, face = "bold"))

ragg::agg_png(OUT, width = 17.3, height = 8.6, units = "in", res = 100, background = "white")
grid::grid.newpage()
print(rates,       vp = grid::viewport(x = 0.25, y = 0.72, width = 0.5, height = 0.56))
print(regions,     vp = grid::viewport(x = 0.75, y = 0.72, width = 0.5, height = 0.56))
print(annual_maps, vp = grid::viewport(x = 0.5,  y = 0.22, width = 1,   height = 0.44))
invisible(dev.off())
cat("Wrote", OUT, "\n")
