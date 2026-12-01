# ============================================================
# Script: deck_allocation_figure.R
# Purpose: Slide-sized version of the allocation-risk figure (CTJ Figure 3) with
#          larger text, drawn from the same stored summary, for the talk deck.
# Author: Andrew Walther
# Created: 2026-10-28
# Dependencies: ggplot2, ragg, pdftoppm (Poppler)
# ============================================================
#
# Run from the project root:  Rscript presentation/tools/deck_allocation_figure.R
#
# Same data and encoding as code/21_downside_by_design.R (thin line 5th-95th
# percentile, thick bar 25th-75th, circle the mean, all relative to SRS's mean in the
# same setting), with three slide changes: base font 17 pt instead of 9, the design
# order and names unchanged, and SRS drawn in dark grey rather than orange so it does
# not read as "worse than SRS" next to the orange cells of the NC accuracy heat map.
# Reads results/allocation_risk/summary/surfaces10/allocation_distribution_by_design.csv
# only; nothing is simulated.

library(ggplot2)

SRC <- "results/allocation_risk/summary/surfaces10/allocation_distribution_by_design.csv"
OUT <- "presentation/figures/deck_allocation_distribution"

dist <- read.csv(SRC)
ids <- c(8, 6, 4, 2, 5, 1, 9)
# "­" prints a true hyphen in pdf(); "-" would print as a minus sign
labels <- c("Incidence­Guided Saturation", "Balanced Quartiles", "Isolation Buffer",
            "High Incidence Focus", "2×2 Blocking", "Checkerboard", "Simple Random Sampling")
f <- dist[dist$Design_ID %in% ids, ]
stopifnot(nrow(f) == 7 * 2 * 2,
          all(table(f$Design_ID, f$Source, f$Regime) == 1L),
          all(is.finite(as.matrix(f[c("Q05", "Q25", "Q75", "Q95", "Mean")]))),
          all(with(f, 0 < Q05 & Q05 <= Q25 & Q25 <= Q75 & Q75 <= Q95 & Mean > 0)))
f$Label <- factor(f$Design_ID, levels = rev(ids), labels = rev(labels))
f$Study <- factor(f$Source, c("grid_surfaces10", "nc_refined"), c("Simulation grid", "North Carolina"))
f$Regime <- factor(f$Regime, c("both", "control_only"),
                   c("Spillover to both arms", "Spillover to controls only"))
f$Benchmark <- f$Design_ID == 9

fig <- ggplot(f, aes(y = Label)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey45") +
  geom_linerange(aes(xmin = Q05, xmax = Q95, color = Benchmark), linewidth = 0.9) +
  geom_linerange(aes(xmin = Q25, xmax = Q75, color = Benchmark), linewidth = 5) +
  geom_point(aes(x = Mean), shape = 21, fill = "white", color = "black", size = 3.2, stroke = 0.9) +
  facet_grid(Study ~ Regime) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8), labels = c("0.5", "1", "2", "4", "8")) +
  scale_color_manual(values = c("FALSE" = "#0072B2", "TRUE" = "#4A4F55"), guide = "none") +
  labs(x = "Error relative to the average SRS allocation (log scale)", y = NULL) +
  theme_minimal(base_size = 17) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", size = 17),
        strip.text.y = element_text(angle = -90),
        panel.spacing = unit(1.2, "lines"))

# Match the standalone slide's wide figure region and keep the meeting deck output.
standalone_distribution <- fig +
  facet_grid(Study ~ Regime, labeller = labeller(Study = c("Simulation grid" = "Grid", "North Carolina" = "NC"))) +
  scale_y_discrete(labels = function(x) sub("\u00ad", "-", x, fixed = TRUE)) +
  theme_minimal(base_size = 28) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 27),
        axis.text.y = element_text(size = 25),  # slightly smaller design labels leave space between rows
        strip.text = element_text(face = "bold", size = 27),
        strip.text.y = element_text(angle = -90),
        panel.spacing = unit(18, "pt"))
ggsave("presentation/figures/standalone_allocation_distribution.png",
       standalone_distribution, width = 18, height = 7.6, dpi = 155, device = ragg::agg_png)

# The two halves of Figure 3 as separate slide figures: the grid half follows the grid
# accuracy slide, and the North Carolina half stays with the case study.
for (study in c("Simulation grid", "North Carolina")) {
  half <- standalone_distribution %+% subset(f, Study == study) + facet_grid(. ~ Regime)
  {
    # Highlight box on the result each half calls out: Incidence-Guided Saturation
    # under controls-only spillover (the row's 5th-95th percentile span, with a margin).
    hit <- subset(f, Study == study & Design_ID == 8 & Regime == "Spillover to controls only")
    stopifnot(nrow(hit) == 1L)
    row_pos <- as.integer(hit$Label)
    box <- data.frame(Regime = hit$Regime, xmin = hit$Q05 / 1.12, xmax = hit$Q95 * 1.12,
                      ymin = row_pos - 0.5, ymax = row_pos + 0.5)
    half <- half + geom_rect(data = box, inherit.aes = FALSE,
                             aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                             fill = NA, color = "#D55E00", linewidth = 1.6)
  }
  stem <- if (study == "Simulation grid") "grid" else "nc"
  ggsave(sprintf("presentation/figures/standalone_allocation_%s.png", stem),
         half, width = 18, height = 5.6, dpi = 155, device = ragg::agg_png)
}

ggsave(paste0(OUT, ".pdf"), fig, width = 15, height = 8.2)
status <- system2("pdftoppm", c("-png", "-r", "150", "-singlefile", shQuote(paste0(OUT, ".pdf")), shQuote(OUT)))
stopifnot(status == 0, file.exists(paste0(OUT, ".png")))
file.remove(paste0(OUT, ".pdf"))
cat("Wrote", paste0(OUT, ".png"), "\n")
