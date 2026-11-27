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

Applied all four MUST findings and fourteen SHOULD findings. The assignment-risk notes distinguish the refined reduction range from the separate split-half check and explain the two SRS denominators. The High Incidence Focus exhibit labels the risk-study ratios separately from the matched incidence sensitivity study. The non-oracle backup makes the rook Checkerboard exception explicit. The treatment-effect-size backup retains the requested pooled chapter figure and gives the control-only queen-grid result separately on the slide.

The writing pass reviewed all titles, display text, and speaker notes. It introduced mean squared error, structural treatment effects, and power in plain language, explained how to read the assignment and risk displays, and qualified the pilot and low-recruitment guidance. The exhibit scripts preserve the numerical inputs. One changes the guidance-card wording and the other labels the B10 comparison columns. They export the updated stand-alone PDF and PNG figures from the same chapter and aggregate inputs.

One SHOULD remains open. The separate Q-16 rehearsal file predates the saturation sensitivity analysis. The B6 and B7 notes give the updated answer. The rehearsal file is outside the authorized edit paths for this build.

Quarto rendered the polished 33-slide deck without warnings. At 1920 × 1080 all exhibits loaded and displayed content fit above the footer. The 13 main slides and 19 backup entries retain the approved order and the notes sum to 20.0 minutes. The on-screen power, case counts, and pilot label match their sources. The manuscript-exhibit tests and the frozen SUDDEN checksums passed. The shared theme is byte-identical to the dissertation scaffold.

| Slide | Final words, excluding exhibit labels and display math |
|---|---:|
| II.0 | 11 |
| II.1 | 18 |
| II.2 | 21 |
| II.3 | 16 |
| II.4 | 8 |
| II.5 | 17 |
| II.6 | 9 |
| II.7 | 25 |
| II.8 | 22 |
| II.9 | 19 |
| II.10 | 21 |
| II.11 | 17 |
| II.12 | 5 |
