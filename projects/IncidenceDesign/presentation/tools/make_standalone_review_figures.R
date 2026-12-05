# ============================================================
# Script: make_standalone_review_figures.R
# Purpose: Draw slide-sized figures from the annual accuracy, incidence and power summaries.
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
# Pooled column: each design's four-year mean MSE divided by SRS's four-year mean MSE
annual_all <- read.csv("application/results/real_sud_rev_20261002/exhibits/yearly_primary_design_means.csv")
pooled_mean <- aggregate(Mean_MSE ~ Design_ID + Regime, annual_all, mean)
srs_pooled <- pooled_mean[pooled_mean$Design_ID == 9L, ]
pooled_mean$srs <- srs_pooled$Mean_MSE[match(pooled_mean$Regime, srs_pooled$Regime)]
stopifnot(!anyNA(pooled_mean$srs))
pooled <- pooled_mean[pooled_mean$Design_ID %in% ids, ]
pooled$Year <- "Pooled"
pooled$Ratio_of_Mean_MSE_SRS <- pooled$Mean_MSE / pooled$srs
stopifnot(nrow(pooled) == 12L)
annual$Year <- as.character(annual$Year)
annual <- rbind(annual[c("Design_ID", "Regime", "Year", "Ratio_of_Mean_MSE_SRS")],
                pooled[c("Design_ID", "Regime", "Year", "Ratio_of_Mean_MSE_SRS")])
annual$design <- factor(annual$Design_ID, levels = rev(ids), labels = rev(designs))
annual$regime <- factor(annual$Regime, levels = names(regimes), labels = regimes)
annual$ratio <- annual$Ratio_of_Mean_MSE_SRS
annual$Year <- factor(annual$Year, levels = c(as.character(years), "Pooled"))
span <- max(abs(log2(annual$ratio)))
accuracy <- ggplot(annual, aes(Year, design, fill = log2(ratio))) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", ratio)), size = 9.0) +
  # Highlight box: guided saturation, all four years, controls-only spillover
  geom_rect(data = data.frame(regime = factor("Controls only", levels = regimes),
                              xmin = 0.5, xmax = length(years) + 1.5, ymin = 0.5, ymax = 1.5),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
            fill = NA, colour = "#13294B", linewidth = 2.2) +
  geom_vline(xintercept = length(years) + 0.5, colour = "#13294B", linewidth = 1.4) +
  facet_wrap(vars(regime), nrow = 1) +
  scale_fill_gradient2(low = "#56B4E9", mid = "#F7F7F7", high = "#D55E00",
                       midpoint = 0, limits = c(-span, span), breaks = log2(c(0.5, 1, 2)),
                       labels = c("0.5", "1", "2"), name = "MSE relative to SRS") +
  labs(x = "Year", y = NULL) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 26),
        axis.text.x = element_text(size = 26, face = "bold"),
        axis.title.x = element_text(size = 27, face = "bold"), strip.text = element_text(size = 27, face = "bold"),
        legend.text = element_text(size = 26), legend.title = element_text(size = 27),
        legend.key.width = grid::unit(2.3, "in"))
ggsave(file.path(out, "standalone_annual_accuracy.png"), accuracy, width = 19.5, height = 6.4, dpi = 155)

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

# Participation and trial power ----
# Match Chapter 3 Figure 3.11. In the saved file, Tau represents the
# intervention coefficient β and Beta represents the incidence coefficient τ.
settings <- read.csv("application/results/methods_ext_2026-10/summaries_v2/a3_settings.csv")
power_designs <- c(`9` = "SRS", `3` = "Saturation Quadrants",
                   `8` = "Guided saturation")
college_counts <- c(15, 20, 25, 29, 30, 35, 40, 45, 50, 58)
college_ticks <- c(15, 20, 29, 40, 50, 58)
power <- subset(settings, Mechanism == "random" & Beta == 0 & Rho == 0.5 &
                  Kappa == 0.8 & Design_ID %in% names(power_designs) & Tau %in% c(1, 1.5))
stopifnot(nrow(power) == length(power_designs) * 2L * 2L * length(college_counts) * length(years),
          setequal(power$N, college_counts), setequal(power$Year, years),
          setequal(power$Regime, names(regimes)),
          all(table(factor(power$Design_ID, levels = names(power_designs)),
                    factor(power$Regime, levels = names(regimes)),
                    factor(power$Tau, levels = c(1, 1.5)),
                    factor(power$N, levels = college_counts),
                    factor(power$Year, levels = years)) == 1L),
          all(is.finite(power$Power_Tdf) & power$Power_Tdf >= 0 & power$Power_Tdf <= 1))
power_mean <- aggregate(Power_Tdf ~ Design_ID + Regime + Tau + N, power,
                        function(values) c(mean = mean(values), lo = min(values), hi = max(values)))
curve <- cbind(power_mean[1:4], as.data.frame(power_mean$Power_Tdf))
curve$design <- factor(power_designs[as.character(curve$Design_ID)], levels = power_designs)
panel_labels <- c("Control only (β = 1)", "Both arms (β = 1)",
                  "Control only (β = 1.5)", "Both arms (β = 1.5)")
curve$panel <- factor(sprintf("%s (β = %s)", sub("Controls only", "Control only", regimes[curve$Regime]),
                              curve$Tau), levels = panel_labels)
stopifnot(!anyNA(curve[c("design", "panel")]),
          all(with(curve, lo <= mean & mean <= hi)))
palette <- setNames(c("#404040", "#00866F", "#0072B2"), power_designs)
participation <- ggplot(curve, aes(N, mean, colour = design, linetype = design, shape = design)) +
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = design), alpha = 0.14, colour = NA) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 3.2) +
  facet_wrap(vars(panel), ncol = 2) +
  scale_colour_manual(values = palette, name = NULL) +
  scale_fill_manual(values = palette, guide = "none") +
  scale_linetype_manual(values = c("solid", "longdash", "dotted"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  scale_x_continuous(breaks = college_ticks) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.4, 0.8, 1),
                     labels = scales::label_percent()) +
  labs(x = "Participating colleges", y = "Power") +
  theme(axis.text = element_text(size = 25), axis.title = element_text(size = 27),
        strip.text = element_text(size = 25, face = "bold"),
        legend.text = element_text(size = 25), panel.spacing = grid::unit(14, "pt"),
        panel.border = element_rect(colour = "#13294B", fill = NA, linewidth = 1.1)) +
  guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))
ggsave(file.path(out, "standalone_participation_power.png"), participation,
       width = 12, height = 8.65, dpi = 155)
