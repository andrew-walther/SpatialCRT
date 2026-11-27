# Part I prelim build report

Author: Andrew Walther

## Build

Built I.0–I.13 and all 15 backup entries. The two maps in I-B11 use separate slides for legibility. Including the backup divider, the deck has 31 slides. The final main note ends at 19.0 minutes. The source archive matches the original deck byte for byte. The shared theme matches the dissertation scaffold. Quarto rendered without warning, all exhibit images loaded at 1920 × 1080, and no content extended below the footer.

The build adds two panels for spillover and dependence, a simulation-design table, two mean-error figures with the SRS mean marked, a colored assignment-risk plot, and the design guidance graphic. New backup exhibits cover assignment-set sizes, weight scales, the 3×3 comparison, neighbor definitions, the two spatial parameters, the full scenario results, and the simulation algorithm. Existing scripted figures are reused where the outline specifies them. The fitted and equilibrium equations remain typeset.

Run `Rscript presentation/tools/make_figures.R --prelim-only` from the SpillSpatialDepSim project directory to regenerate the new exhibits. It reads saved results and only writes the new PDF and PNG pairs. Cairo could not load on the build machine. The new figures use native vector PDF fallback here.

## I.7 assignment investigation

The assignment investigation in the overnight summary was reused. Its counts and ranges follow.

On the 2×4 grid with control-only spillover, ψ = 0.5 and ρ = 0, the 22 assignments in the low-MSE group were exactly the assignments that left at least one control without a treated rook neighbor. The groups were separated by a gap from 0.00722020 to 0.24384176 in the sorted MSEs.

| Exposure among controls | SRS assignments | Per-assignment MSE range |
|---|---:|---:|
| At least one unexposed control | 22 | 0.00059282–0.00722020 |
| Every control exposed | 48 | 0.24384176–0.26829384 |

The low-MSE assignment IDs are 1, 2, 3, 4, 6, 7, 9, 16, 17, 34, 36, 37, 55, 62, 63, 64, 65, 66, 67, 68, 69, and 70. IDs are the saved row indices for the treatment combinations. We classified exposure using the simulation's rook-neighbor list and checked that the 48 fully exposed assignments matched exactly the rows with missing ψ MSE. The two BSS assignments, which are also included in the 70 SRS assignments, had MSEs of 0.25490969 and 0.26829384. The overall SRS mean was 0.17278011 and the BSS mean was 0.26160177. The separation supports naming the unexposed-control group in the script for this scenario.

The saved sources are the 2×4 control-only β and ψ result files at ψ = 0.5 and ρ = 0, and the simulation's rook-neighbor definition in `tools/load_results.R`.

## I.8 downside risk

The setup reads the row in `figures/bss_rank_among_srs.csv` for both-arms spillover at ψ = 0.5 and ρ = 0.01 on the 2×4 grid and checks both maxima against the existing result loader. The worst assignment under SRS has MSE 1.03054602 and the worse BSS assignment has MSE 0.18596260. The notes display 1.03 and 0.19.

## Main slide text counts

Counts include the title and visible slide text. They exclude embedded figure labels and display math.

| Slide | Words |
|---|---:|
| I.0 | 11 |
| I.1 | 19 |
| I.2 | 27 |
| I.3 | 19 |
| I.4 | 17 |
| I.5 | 13 |
| I.6 | 9 |
| I.7 | 29 |
| I.8 | 29 |
| I.9 | 27 |
| I.10 | 25 |
| I.11 | 16 |
| I.12 | 8 |
| I.13 | 38 |

## Review and polish

Applied all three MUST and ten SHOULD findings. The guidance distinguishes the simulated mean-error comparison from whether treatment and spillover can be estimated separately. The weight backup explains the subject-level generator and fit, reports the approximate scale conversion, and distinguishes that calculation from the saved estimate. The buffer diagram now removes only the four edge neighbors and shows a complete legend.

The writing pass shortened titles and labels, introduced the assignment and exposure terms before using them, distinguished the theoretical MSE decomposition from what the simulation computes, and clarified the backup answers. The polished I.7 and I.8 notes use the saved findings. The full result table remains in the backup I-B14.

One SHOULD remains open. The approved publication credit makes I.13 longer than the text guide when the credit is included. The slide keeps the full credit at the bottom.

The final 31-slide render had no warnings, and the 1920 × 1080 check found no clipping or missing exhibits. The notes sum to 19.0 minutes. Shared theme files match the scaffold.

| Slide | Final words, excluding exhibit labels and display math |
|---|---:|
| I.0 | 11 |
| I.1 | 19 |
| I.2 | 27 |
| I.3 | 19 |
| I.4 | 18 |
| I.5 | 13 |
| I.6 | 9 |
| I.7 | 21 |
| I.8 | 21 |
| I.9 | 23 |
| I.10 | 24 |
| I.11 | 16 |
| I.12 | 8 |
| I.13 | 38 |
