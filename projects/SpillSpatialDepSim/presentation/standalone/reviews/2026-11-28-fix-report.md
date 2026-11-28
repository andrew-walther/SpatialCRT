# Standalone spillover deck fix report

Author: Andrew Walther

Date: 2026-11-28

Slide numbers refer to the deck as reviewed. The weight-scale move shifts later main slides up one position.

| Review item | Disposition |
|---|---|
| MUST-FIX 1 and author decision a | Wrote a spoken script for every main slide, including how to read the displays and transitions between results. Recalculated the running times at approximately 150 spoken words per minute. |
| MUST-FIX 2 and decision b | Kept the aliasing slide in its reviewed position. Added the β̂ estimates β − ψ caveat to the guidance and take-home, scoped to the 2×4 and 3×4 grids. Replaced the guidance image with three text cards. Added the computed 22/48 split to the grid results. |
| MUST-FIX 3 and decision d | Specified generating dependence in the title and gave the grid, spillover regime, ψ and ρ in the figure note. Showed the maximum SRS and BSS MSEs in large cards. The backup shows the no-dependence comparison. |
| SHOULD-FIX 4 and decision c | Moved the weight-scale slide to backup and kept the answer to the rehearsal question about the different weights. Its notes explain the matched-weight diagnostic and its failure to reproduce the saved original-weight BSS mean. The limitations slide follows the author’s decision. |
| SHOULD-FIX 5–8 and decision f | Scoped the near tie at the largest spillover strength, distinguished the trial-specific guidance from the general take-home, and added the irregular-map caption. Throughout the script and backup, BSS assignments are checkerboards, with near-checkerboards on the odd 3×3 grid. |
| SHOULD-FIX 9–13 | Made the SRS-to-BSS counts large and put the simulation procedure on the main slide instead of repeating the counts. Added reading notes and the two exposure groups to the results slides. Named β as the target. Grouped the background into analysis and design and added the three simulation conditions. |
| SHOULD-FIX 14–15 | Replaced the duplicate dependence plot with the no-dependence version and matched the title of the randomization-test backup to the assignment counts. |
| SHOULD-FIX 16–19 and decision e | Redrew the figures with consistent assignment and spillover wording, colored the neighbor diagram navy and amber, moved division headings away from district numbers, and limited the full results display to a readable 2×4 table. Used `fig-full` on slide images. The standalone now loads its own copy of SUDDEN’s `deck.css`. |
| NITs | Added menu titles and the thank-you navigation note, updated the probation and 3×3 wording, cleaned up the figure notes and notation, and removed unused setup values. Added the arguments to the potential-outcomes backup and folded the bare parameter slide into the background. Moved replaced exhibits to the presentation archive. |

## Numbers and figure sources

- The deck's setup cross-checks per-assignment MSE, the saved rank summary and the corrected grid tables through `presentation/tools/load_results.R`. The 2×4 controls-only split at ψ = 0.5 and ρ = 0 gives 22 assignments with at least one unexposed control and 48 with all controls exposed. The latter range is 0.24–0.27 MSE. The opposite comparison at ρ = 0.01 gives maximum MSE 2.39 under SRS and 0.19 under BSS. At ρ = 0, both maxima are 0.268. The setup checks that all rectangular-grid BSS assignments expose every control and that one 3×3 BSS assignment does so.
- The weight-scale backup uses the saved 2×4 ρ bias file for the median fitted ρ and the frozen simulation settings for generating ρ. At generating ρ = 0.01 the median assignment-level mean fitted ρ is about 0.50. The notes cite `review/notes/2026-10-28-rho-scale-note.md` for the exploratory diagnostic.
- `presentation/tools/make_standalone_review_figures.R` draws the neighbor and exposure diagrams, assignment distributions, rank plot, no-dependence comparison, weight matrices and district map. It reads existing aggregate and per-assignment files, checks the expected rows and the BSS maxima, and uses the existing district key and cached county boundaries. The backup result tables come directly from the saved summary in the Quarto render.
- The original guidance image, duplicate algorithm and risk exhibits, full-grid results exhibit and short parameter slide are in the presentation archive. The original shared graphics are available for the conference and prelim decks.

## Timing and visual check

- 23 main slides and 13 backups, 36 slides total. The running total is 24.25 minutes. The script has about 3,686 spoken words, approximately 152 per minute.
- Rendered with RStudio Quarto and captured all 36 slides at 1920 × 1080 in headless Chrome. Inspected every screenshot and checked the corrected exposure markers, division headings, and enlarged worst-case values. No visible clipping or overflow. The county names in the managed-care backup and some small figure labels remain below about 20 px. A few short methods, guidance and backup slides retain open space.

## Left for Andrew

- Chapter 2 lines 546–551 say row-normalized rook weights are used “throughout.” The simulation generated outcomes with binary subject-level weights and the fitted model used row-normalized weights. The chapter sentence should distinguish generation from fitting. The deck places the explanation and the limited matched-weight diagnostic in backup. The chapter, analysis, results and manuscript were outside this revision.
- The SUDDEN source still has theme and figure paths relative to its prior directory layout, as the review noted. That deck was outside this revision.
