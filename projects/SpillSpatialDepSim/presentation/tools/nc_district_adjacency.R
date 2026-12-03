# ============================================================
# Script: nc_district_adjacency.R
# Purpose: Count district pairs that share a border on the illustrated NC
#          block stratified assignment (Part I district-assignment slide).
# Author: Andrew Walther
# Created: 2026-12-03
# Dependencies: dplyr, sf, tigris (2023 cartographic county boundaries)
# Run from the SpillSpatialDepSim project root: Rscript presentation/tools/nc_district_adjacency.R
# ============================================================
suppressMessages({library(dplyr); library(sf)})
options(tigris_use_cache = TRUE)
# County -> district -> division key (district 19 is split into 19A and 19B).
keys <- read.csv("data/NC_County_Assignments.csv", colClasses = "character") %>%
  transmute(county = trimws(County), district = trimws(District), division = trimws(Division))
nc <- tigris::counties(state = "NC", cb = TRUE, year = 2023, progress_bar = FALSE) %>%
  select(county = NAME, geometry) %>% left_join(keys, by = "county")
districts <- nc %>% group_by(division, district) %>% summarise(geometry = st_union(geometry), .groups = "drop")
# Intervention districts: the same list used for the map in make_standalone_review_figures.R.
treated <- c("1","3","4","7","10","12","13","15","19A","19B","21","23","24","27","30")
districts$treated <- districts$district %in% treated
# Rook-style adjacency: boundaries share a segment (dimension 1), not only a corner point.
adj <- suppressWarnings(st_relate(districts, districts, pattern = "F***1****"))
pairs <- do.call(rbind, lapply(seq_along(adj), function(i) data.frame(i = i, j = adj[[i]])))
pairs <- pairs[pairs$i < pairs$j, ]
both_treated <- districts$treated[pairs$i] & districts$treated[pairs$j]
both_control <- !districts$treated[pairs$i] & !districts$treated[pairs$j]
cat("Districts:", nrow(districts), " intervention:", sum(districts$treated), "\n")
cat("Bordering pairs:", nrow(pairs), " both intervention:", sum(both_treated),
    " both control:", sum(both_control), "\n")
print(table(districts$division, districts$treated))
