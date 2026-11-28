# ============================================================
# Script: make_standalone_review_figures.R
# Purpose: Draw slide-sized figures from the annual accuracy and incidence summaries.
# Author: Andrew Walther
# Created: 2026-11-28
# Dependencies: ggplot2, scales
# ============================================================
# Run from the IncidenceDesign project directory.

suppressPackageStartupMessages(library(ggplot2))
theme_set(theme_minimal(base_size = 19) +
            theme(panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold"),
                  legend.position = "bottom",
                  plot.margin = margin(12, 16, 12, 16)))
out <- "presentation/figures"
regimes <- c("Controls only", "Both arms")
names(regimes) <- c("control_only", "both")

# Yearly mean squared error relative to SRS ----
designs <- c("Checkerboard", "High Incidence Focus", "Isolation Buffer",
             "2×2 Blocking", "Balanced Quartiles", "Guided saturation")
ids <- c(1L, 2L, 4L, 5L, 6L, 8L)
annual <- read.csv("application/results/real_sud_rev_20261002/exhibits/yearly_primary_design_means.csv")
annual <- subset(annual, Design_ID %in% ids)
years <- 2018:2021
stopifnot(nrow(annual) == 48L, all(annual$Year %in% years),
          all(table(factor(annual$Year, levels = years),
                    factor(annual$Regime, levels = names(regimes)),
                    factor(annual$Design_ID, levels = ids)) == 1L),
          all(annual$Ratio_of_Mean_MSE_SRS > 0), setequal(annual$Regime, names(regimes)))
annual$design <- factor(annual$Design_ID, levels = rev(ids), labels = rev(designs))
annual$regime <- factor(annual$Regime, levels = names(regimes), labels = regimes)
annual$ratio <- annual$Ratio_of_Mean_MSE_SRS
span <- max(abs(log2(annual$ratio)))
accuracy <- ggplot(annual, aes(factor(Year), design, fill = log2(ratio))) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", ratio)), size = 7) +
  facet_wrap(vars(regime), nrow = 1) +
  scale_fill_gradient2(low = "#56B4E9", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-span, span), breaks = log2(c(0.5, 1, 2)),
                       labels = c("0.5", "1", "2"), name = "MSE relative to SRS") +
  labs(x = "Planning year", y = NULL) + theme(panel.grid = element_blank())
ggsave(file.path(out, "standalone_annual_accuracy.png"), accuracy, width = 14, height = 5.3, dpi = 160)

# Incidence coefficient rejection, independent uniform incidence ----
inc <- read.csv("results/incidence_coef_2026-11/full/summary/performance.csv")
inc <- subset(inc, Intervention_Grid == "All_Beta" & Estimator == "oracle" &
                Coefficient == "X" & Neighbor_Type == "queen" & Incidence_Mode == "iid")
stopifnot(nrow(inc) == 90L, all(is.finite(inc$Power_Tdf)),
          !anyDuplicated(inc[c("Design", "Spillover_Type", "Incidence_Coef")]))
inc$regime <- factor(inc$Spillover_Type, levels = names(regimes), labels = regimes)
inc$series <- ifelse(inc$Design == "Design 2", "High Incidence Focus",
                     ifelse(inc$Design == "Design 9", "Simple random sampling", "Other designs"))
emphasis <- subset(inc, series != "Other designs")
stopifnot(nrow(emphasis) == 20L,
          identical(round(sort(subset(emphasis, Incidence_Coef == 1 &
                                        series == "High Incidence Focus")$Power_Tdf), 3), c(0.293, 0.303)))
rejection <- ggplot(inc, aes(Incidence_Coef, Power_Tdf, group = Design, colour = series)) +
  geom_hline(yintercept = 0.05, colour = "grey45", linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_line(data = emphasis, linewidth = 1.0) +
  geom_point(data = emphasis, aes(shape = series), size = 4.0) +
  facet_wrap(vars(regime)) +
  scale_colour_manual(values = c("High Incidence Focus" = "#AD4B00", "Other designs" = "#AAB3BB",
                                 "Simple random sampling" = "#17365D")) +
  scale_shape_manual(values = c("High Incidence Focus" = 17, "Simple random sampling" = 16),
                     guide = "none") +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  scale_x_continuous(breaks = sort(unique(inc$Incidence_Coef))) +
  labs(x = expression("Incidence coefficient " * tau), y = "Two-sided rejection rate", colour = NULL)
ggsave(file.path(out, "standalone_incidence_rejection.png"), rejection, width = 13, height = 5.6, dpi = 160)
