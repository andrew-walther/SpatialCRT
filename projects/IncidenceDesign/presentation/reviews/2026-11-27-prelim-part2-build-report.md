# Part II prelim build report

Author: Andrew Walther

## Build

Built the 13 main slides, a backup divider, and all 19 backup entries. The main running total is 20.0 minutes. Quarto rendered without warnings. The 1920 × 1080 layout check found no content beyond the footer and no missing exhibits. The frozen SUDDEN source and HTML match their pre-build SHA-256 checksums. The shared theme matches the dissertation scaffold byte for byte.

The main exhibit script exports six figure pairs, including the colleges-needed figure filtered to the six detailed designs and SRS. It reuses the approved annual incidence map, adds group labels to the grid assignment panels, and removes draw-specific counts from the North Carolina assignment examples. The backup exhibit script exports 16 PDF and PNG pairs. B4, B6, and B15 use an equation or short slide text. B1 uses the chapter's actual treatment budgets, including the North Carolina exceptions. B19 retains the requested chapter plot pooled across regimes and identifies the control-only claim in its notes.

The setup uses only service-area aggregates and saved simulation summaries. It checks unique annual service-area rows and sums the annual counts and person-years. For power, it checks one row per design and year in the selected participation setting and averages the corrected t-test power across years. The deck displays 23,523 presumed deaths over 25,594,321 person-years and power of 51.8% for SRS and 63.3% for guided saturation in the specified control-only setting. The existing manuscript-exhibit test passed.

To regenerate the figures from the IncidenceDesign project directory, run `Rscript presentation/tools/make_prelim2_main_figures.R` and `Rscript presentation/tools/make_prelim_part2_backup_figures.R`. Then render `prelim_part2_talk.qmd` with RStudio Quarto from `presentation/`. R could not load its Cairo graphics device on this host. The scripts use native Quartz or Quartz with Cairo conversion for new PDFs.

## Main slide word counts

Counts include the title and visible slide text. They exclude exhibit labels and display math.

| Slide | Words |
|---|---:|
| II.0 | 11 |
| II.1 | 18 |
| II.2 | 21 |
| II.3 | 16 |
| II.4 | 8 |
| II.5 | 17 |
| II.6 | 9 |
| II.7 | 26 |
| II.8 | 22 |
| II.9 | 19 |
| II.10 | 26 |
| II.11 | 17 |
| II.12 | 7 |


## Review and polish

Paused at the build checkpoint at the author's request. The separate first-pass review, writing pass, fixes, and verification of the polished deck are pending. No findings have been counted.
