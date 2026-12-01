# ============================================================
# Script: deck_cc_service_map.R
# Purpose: Draw the county-to-college service-area map for the standalone Part II
#          deck with a seven-column legend that spans the map width. The manuscript
#          map (application/code/manuscript_maps.R) is not changed.
# Author: Andrew Walther
# Created: 2026-12-01
# Dependencies: ggplot2, sf, tigris, ggpattern, PIL via python3 (and via the sourced map scripts)
# ============================================================
#
# Run from the project root:  Rscript application/code/deck_cc_service_map.R
# Writes: presentation/figures/cc_service_areas_deck.png (cropped to its content)

rs_companion_define_only <- TRUE
source("application/code/render_real_sud_companion.R")
source("application/code/nc_community_college_map.R")

options(tigris_use_cache = TRUE)
Sys.setenv(TIGRIS_CACHE_DIR = normalizePath("application/results/tigris_cache"))

# Same builder as the manuscript map; only the legend layout differs.
# ncol = 7 puts the 58 colleges in 9 rows; labels are 9 pt (7 pt in the manuscript copy).
p <- generate_county_borders_map(get_nc_cc_data(), show_title = FALSE) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      title = "Primary Serving College", ncol = 7, title.position = "top",
      label.theme = ggplot2::element_text(size = 9), keywidth = 0.6, keyheight = 0.6,
      override.aes = list(pattern = "none")
    )
  ) +
  ggplot2::theme(legend.title = ggplot2::element_text(face = "bold", size = 12),
                 legend.text = ggplot2::element_text(size = 9),
                 legend.box.just = "center")

out <- "presentation/figures/cc_service_areas_deck.png"
ggplot2::ggsave(out, p, width = 12, height = 8, dpi = 300, bg = "white")
# Trim the white margin (30 px kept), as refresh_figures.sh does for the manuscript copy
trim <- sprintf(paste0("from PIL import Image, ImageChops; im = Image.open('%s').convert('RGB'); ",
  "b = ImageChops.difference(im, Image.new('RGB', im.size, (255, 255, 255))).getbbox(); ",
  "im.crop((max(0, b[0]-30), max(0, b[1]-30), min(im.width, b[2]+30), min(im.height, b[3]+30))).save('%s')"), out, out)
stopifnot(system2("python3", c("-c", shQuote(trim))) == 0)
cat("Wrote", out, "\n")
