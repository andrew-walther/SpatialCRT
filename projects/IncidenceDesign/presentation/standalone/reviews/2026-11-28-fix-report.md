# Standalone incidence design deck fix report

Author: Andrew Walther

Date: 2026-11-28

Backup numbers refer to the deck reviewed on November 28.

| Review item | Disposition |
|---|---|
| M1, population reach | Corrected the reach order to 8, 6, 2, 4, 5, 1, 9. The setup matches each distinct saved design name by ID, checks the seven display names, and checks that every design contributes all four years. |
| M2 and S13, saturation designs | Defined Incidence-Guided Saturation Quadrants and its short name on slide 11. Introduced Saturation Quadrants as the same shares in random regional order. Kept both designs in the take-home. |
| M3, core teaching text | Restored the trial question on slide 4, the comparison gap on slide 6, and the estimator, SRS and ratio definitions on slide 10. The accompanying notes retain detail on the simulations and the adjusted interval. |
| M4, both-arms result | Slides 13 and 21 state the paired grid result and give SRS and the saturation designs as reasonable choices. The point estimates in North Carolina are described separately. |
| S1–S4, scope and teaching | Identified extreme grid and refined NC tail scenarios. Labeled the percentages as power at β = 1. Added the participation-table averaging scope, preferential volunteering result, and the treatment design and participation cautions. |
| S5, B20 | Retitled the slide around the pooled figure. Its fig-note describes the separate controls-only result and cites Chapter 3. Removed the exhibit label. |
| S6, B15 | Distinguished the rejection range with 15 colleges from the all-size range in the notes. |
| S7, inline numbers | Uses ordered first and last saved annual rates and the ceiling of the saved both-arms sample-size range. |
| S8, equation | Shortened underbrace labels, repaired the delimiters, defined independent normal errors and aligned the spillover definitions with S(Z). |
| S9–S10, spacing and text | Added reading keys for grid ratios, annual accuracy and allocation risk. Redrew the annual accuracy panel with controls only first, and redrew B5 for independent uniform incidence so its axes and legend can be read. Some dense shared panels retain smaller lettering. |
| S11, captions | Removed duplicate captions and used figure notes for the remaining captions. |
| S12 and S14, notes and limitations | Reordered the spoken outline, restored the application-pipeline explanation in slides 15–16, and stated why including the true spillover form matters. Named the spatial-model sensitivity and the Bayesian CAR exception. |
| S15, backup overlap | Moved the separate regional treatment shares slide to `presentation/archive/2026-11-28-saturation-targets-slide.qmd` and folded its context into the saturation-spread backup. B17 summarizes accuracy sensitivity. B19 keeps the treatment-estimand explanation in two cards. The previous comparison-table slide is archived alongside the regional-shares slide. |
| N1–N9 | Fixed the exposure wording, named questions in backup notes, removed correction history, reordered the annual panels, added menu titles and labeled college-level power columns. The legacy paired-comparison backup retains its open-circle reference markers. The thank-you layout follows SUDDEN. |

## Numbers and figure scripts

- High Incidence Focus treats 29 colleges on average and reaches about 22–24% of working-age adults. Isolation Buffer treats 15.89 on average and reaches about 27%. Both rows come from `application/results/real_sud_rev_20261002/exhibits/yearly_primary_design_means.csv`, checked against Chapter 3 line 486.
- Slide 13's 36.7% lower MSE for Saturation Quadrants comes from Chapter 3 line 285. The in-slide power requirement of 35–37 colleges comes from `a3_n80_summary.csv`. The 84 → 101 statewide rate uses the first and last years in `observed_cluster_inputs.csv`. Tail ratios are computed from `downside_by_design.csv`. Chapter 3 lines 370 and 499–552 give their respective scopes. The preferential participation and both-arms guidance refer to lines 583 and 599–605.
- `presentation/tools/make_standalone_review_figures.R` reads the annual summary and `results/incidence_coef_2026-11/full/summary/performance.csv`. It checks the design-by-year-by-regime grid and the incidence-specific rejection results before writing the two slide figures. The annual tiles show the ratio of mean error to SRS. The rejection plot selects independent uniform incidence and highlights High Incidence Focus and SRS within the two spillover regimes.

## Timing and visual check

- 23 main slides and 20 backups, 43 slides total. Main notes total 19.75 minutes and retain the reviewed running times.
- Rendered with RStudio Quarto and captured all 43 slides at 1920 × 1080. Reviewed every screenshot and checked the final pass for changes. No visible clipping or overflow. Some shared figure labels remain below the approximate 20 px target, especially the service-area legend, the designs grid labels, and the power panels on slide 20. Several short text and backup slides retain open space.
- The Chapter 3 source and the SUDDEN deck are outside this revision.
