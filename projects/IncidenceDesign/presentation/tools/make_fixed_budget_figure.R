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
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "#E9F0F7"),
        strip.text = element_text(face = "bold", colour = "#17365D"))

pdf_path <- file.path(out, "fixed_budget_layout.pdf")
ggsave(pdf_path, p, width = 12.2, height = 4.9, device = "pdf")
result <- system2("pdftocairo", c("-png", "-singlefile", "-r", "190",
                                shQuote(pdf_path), shQuote(file.path(out, "fixed_budget_layout"))))
stopifnot("PDF rasterization failed" = result == 0L)
cat("Wrote", file.path(out, "fixed_budget_layout.png"), "\n")

# Example allocations on the NC map ----
# One illustrative 25-college allocation per layout: the first sampled draw saved in
# allocations.csv. Assignment strings follow the row order of W and setup$clusters.
suppressPackageStartupMessages(library(sf))
setup <- readRDS(file.path(project, "application/results/real_sud_rev_20261002/setup.rds"))
g <- sf::st_simplify(setup$clusters, dTolerance = 250)       # display only
W <- setup$weights$queen$W
stopifnot(nrow(g) == 58L, identical(dim(W), c(58L, 58L)))
alloc <- read.csv(file.path(project, "results/fixed_budget_layout/allocations.csv"),
                  colClasses = c(Assignment = "character"))
shown <- c("Random", "Spread", "Single block", "Several blocks", "Incidence-Guided Saturation")
shown_label <- c("SRS (random)", "Spread apart", "Single block", "Three separated blocks",
                 "Guided saturation")
maps <- do.call(rbind, lapply(seq_along(shown), function(i) {
  a <- subset(alloc, M == 25 & Layout == shown[i] & Draw == 1)
  stopifnot(nrow(a) == 1L)
  z <- as.integer(strsplit(a$Assignment, "")[[1]])
  stopifnot(length(z) == 58L, sum(z) == 25L,
            # row order check: treated-neighbor pairs recomputed from W must equal the saved count
            sum((W > 0)[z == 1L, z == 1L]) / 2 == a$Treated_Edges)
  m <- g
  m$Layout <- shown_label[i]
  m$Treatment <- factor(z, levels = 0:1, labels = c("Control", "Treated"))
  m
}))
maps$Layout <- factor(maps$Layout, levels = shown_label)
pm <- ggplot(maps) +
  geom_sf(aes(fill = Treatment), colour = "white", linewidth = 0.12) +
  scale_fill_manual(values = c(Control = "#E0E7EF", Treated = "#1F5FA6"), name = NULL) +
  facet_wrap(~ Layout, nrow = 1) +
  theme_void(base_size = 14) +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0),
        strip.text = element_text(size = 13, margin = margin(b = 2)))
map_pdf <- file.path(out, "fixed_budget_maps.pdf")
ggsave(map_pdf, pm, width = 12.2, height = 1.75, device = "pdf")
result <- system2("pdftocairo", c("-png", "-singlefile", "-r", "190",
                                shQuote(map_pdf), shQuote(file.path(out, "fixed_budget_maps"))))
stopifnot("PDF rasterization failed" = result == 0L)
cat("Wrote", file.path(out, "fixed_budget_maps.png"), "\n")
