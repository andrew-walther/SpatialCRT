# ============================================================
# Script: make_fixed_budget_figure.R
# Purpose: Draw the Part II backup figure for the fixed-budget layout experiment.
# Author: Andrew Walther
# Created: 2026-12-05
# Dependencies: ggplot2, Poppler (pdftocairo)
# Input: results/fixed_budget_layout/summary.csv (written by code/33_fixed_budget_layout*.R
#        on branch exp/fixed-budget-layout; not on main until that branch is merged).
# ============================================================

suppressPackageStartupMessages(library(ggplot2))

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
tools_dir <- dirname(normalizePath(script, mustWork = TRUE))
project <- normalizePath(file.path(tools_dir, "../.."), mustWork = TRUE)
summary_csv <- file.path(project, "results/fixed_budget_layout/summary.csv")
stopifnot("Fixed-budget summary.csv not found (check out exp/fixed-budget-layout)" = file.exists(summary_csv))
out <- file.path(tools_dir, "../figures")

# Data ----
s <- read.csv(summary_csv, stringsAsFactors = FALSE)
# Direct effect (beta) at the larger budget; MSE ratio to Random at the same
# budget, regime and rho, with Monte Carlo intervals from the saved summary.
d <- subset(s, Effect == "Beta" & M == 25)
stopifnot(nrow(d) == 2 * 2 * 7)

layout_order <- c("Random", "Spread", "Single block", "Highest-incidence block",
                  "Several blocks", "Saturation Quadrants", "Incidence-Guided Saturation")
layout_label <- c("SRS (random)", "Spread apart", "Single block", "Highest-incidence block",
                  "Three separated blocks", "Saturation Quadrants", "Incidence-Guided Saturation")
d$Layout <- factor(d$Layout, levels = rev(layout_order), labels = rev(layout_label))
d$Regime <- factor(d$Regime, levels = c("control_only", "both"),
                   labels = c("Spillover reaches controls only", "Spillover reaches both arms"))
d$Rho <- factor(d$Rho, levels = c(0, 0.5), labels = c("0", "0.5"))

p <- ggplot(d, aes(x = Ratio, y = Layout, colour = Rho)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = Ratio_Lower, xmax = Ratio_Upper), height = 0,
                 position = position_dodge(width = 0.6), linewidth = 0.9) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  facet_wrap(~ Regime) +
  scale_x_log10(breaks = c(0.6, 0.8, 1, 1.5, 2, 2.5)) +
  scale_colour_manual(values = c("0" = "#17365D", "0.5" = "#C8651B"), name = expression(rho)) +
  labs(x = "Direct-effect MSE relative to SRS with 25 treated colleges (log scale; below 1 is better)",
       y = NULL) +
  theme_bw(base_size = 15) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "#E9F0F7"),
        strip.text = element_text(face = "bold", colour = "#17365D"))

pdf_path <- file.path(out, "fixed_budget_layout.pdf")
ggsave(pdf_path, p, width = 12.2, height = 6.2, device = "pdf")
result <- system2("pdftocairo", c("-png", "-singlefile", "-r", "190",
                                shQuote(pdf_path), shQuote(file.path(out, "fixed_budget_layout"))))
stopifnot("PDF rasterization failed" = result == 0L)
cat("Wrote", file.path(out, "fixed_budget_layout.png"), "\n")
