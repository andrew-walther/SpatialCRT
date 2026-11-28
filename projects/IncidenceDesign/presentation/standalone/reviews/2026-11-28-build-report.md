# Standalone incidence design deck build

Author: Andrew Walther

2026-11-28

The deck has 23 timed slides and 21 backups. The slide timings allot 19 minutes
45 seconds.

| Slide | Title | Minutes | Running minutes |
|---:|---|---:|---:|
| 1 | Title | 0.5 | 0.5 |
| 2 | Outline | 0.25 | 0.75 |
| 3 | Sudden unexpected death takes a large and uneven toll on working-age adults | 0.75 | 1.5 |
| 4 | Dr. Simpson's Lenoir County pilot is the starting point for a statewide trial | 1 | 2.5 |
| 5 | When a program reaches neighbors, a simple comparison can miss its effect | 0.75 | 3.25 |
| 6 | Analysis methods exist, but guidance on which clusters to treat is thin | 0.5 | 3.75 |
| 7 | The trial's clusters are North Carolina's 58 community college service areas | 1 | 4.75 |
| 8 | Spillover can reach only the untreated colleges, or every college | 1 | 5.75 |
| 9 | One outcome model links treatment, spillover, incidence and neighbors | 1.25 | 7 |
| 10 | We judge each design by its average error, its intervals and its worst allocations | 1 | 8 |
| 11 | Six designs and simple random sampling choose treated clusters differently | 1.25 | 9.25 |
| 12 | The grid study varied each condition a trial cannot fix in advance | 0.5 | 9.75 |
| 13 | On the grid, the spillover regime decides which design has the lowest error | 1.25 | 11 |
| 14 | SUD deaths were identified from death certificates with a validated algorithm | 0.75 | 11.75 |
| 15 | SUD incidence is uneven across North Carolina and shifts from year to year | 0.75 | 12.5 |
| 16 | Each design was adapted to the map before we looked at any results | 1 | 13.5 |
| 17 | With 58 colleges, guided saturation had lower error than SRS under controls-only spillover | 1.25 | 14.75 |
| 18 | Under controls-only spillover, guided saturation lowers the risk of an unlucky allocation | 1 | 15.75 |
| 19 | Recruitment and spillover determine how many colleges a trial needs | 1.25 | 17 |
| 20 | If fewer colleges join, the saturation advantage shrinks | 0.75 | 17.75 |
| 21 | Consider the two saturation designs first when spillover reaches mainly controls | 1 | 18.75 |
| 22 | Key assumptions remain, and the next step is to define the endpoint and size the trial | 0.75 | 19.5 |
| 23 | Thank you! | 0.25 | 19.75 |
| 24 | Backup · Full rules for each design on the grid and the North Carolina map | Backup |  |
| 25 | Backup · Two additional designs vary saturation and balance | Backup |  |
| 26 | Backup · Eight-design paired comparisons with SRS | Backup |  |
| 27 | Backup · What the incidence coefficient $\tau$ measures | Backup |  |
| 28 | Backup · Every grid fit estimates $\tau$ | Backup |  |
| 29 | Backup · The trial team proposed four regional treatment shares | Backup |  |
| 30 | Backup · Wider saturation spreads help under control-only spillover | Backup |  |
| 31 | Backup · Guided saturation targets more incidence where regions differ | Backup |  |
| 32 | Backup · Under rook neighbors, Checkerboard cannot separate $\beta$ and $\psi$ | Backup |  |
| 33 | Backup · High Incidence Focus is less accurate when incidence shifts the outcome | Backup |  |
| 34 | Backup · Mean and worst-decile error relative to SRS | Backup |  |
| 35 | Backup · Treating half the colleges does not always reach half the population | Backup |  |
| 36 | Backup · A one-SD college effect is about 0.3 SD per professional | Backup |  |
| 37 | Backup · Power by number of participating colleges | Backup |  |
| 38 | Backup · The adjusted $t$ interval holds coverage near 95% | Backup |  |
| 39 | Backup · Omitting spillover biases treatment estimates in identifiable grid settings | Backup |  |
| 40 | Backup · Other spatial models give similar design guidance | Backup |  |
| 41 | Backup · Other forms of spillover | Backup |  |
| 42 | Backup · The spatial model changes what the treatment coefficient measures | Backup |  |
| 43 | Backup · At larger effects, Isolation Buffer catches up under control-only spillover | Backup |  |
| 44 | Backup · Questions for the trial team | Backup |  |

## Changes to the October SUDDEN results

| Result | October slide | Standalone |
|---|---|---|
| Control-only grid reduction for guided saturation | 37%, mean MSE 0.136 versus 0.215 | Paired reduction 36.9%, mean MSE 0.135 versus 0.215 |
| Both-arms grid increase for guided saturation | 8% | Paired increase 8.3% |
| Grid ratio cells and SRS means in the table | Ratios shown to two decimals and SRS means to three | Same rounded cells, regenerated from saved results |
| Grid coverage | 94–95% | 0.946–0.950 pooled over regimes, 0.942–0.951 across separate cells using t plus df |
| Case count and person-years | 23,523 and 25.6 million | 23,523 and exact 25,594,321. Includes heart-failure deaths. |
| Pooled rate across service areas | About 45–195 per 100,000 | 45.3–194.9 per 100,000 |
| Guided-saturation NC accuracy under controls only | About 21–30% lower | 21.1–29.9% lower, with Saturation Quadrants 27.4% lower on average |
| NC accuracy under both arms | Within about 3% of SRS | Guided saturation 0.074–0.077 by year, SRS 0.076 |
| Risk under controls only | Lower allocation risk | Worst tenth at 0.55 of SRS on the grid and 0.68 in NC. Refined NC settings 20.7–43.4% lower with uncertain tail membership. |
| Power with 58 colleges and β = 1, controls only | About 53% and 64% | 51.8% SRS and 63.3% guided saturation for the exact college-level effect. The approximate 0.3-SD individual-effect translation is a separate calculation. |
| Colleges needed for 80% power | About 36 with spillover in both arms and a one-SD effect | 35–37 for the displayed feasible designs. With controls-only spillover and β = 1.5, guided saturation needs 28 and SRS 32. |
| Participation ratios, controls only | 22%, 9%, 5%, about 1% lower with 58, 40, 29, and 20 colleges | Same rounded values regenerated from the current guidance table |
| Individual-effect translation | Table for 29 and 58 colleges | Regenerated with the t plus df values. Rounded cells match. |
| Geographic reach | About half the population for most designs | Year and design cells regenerated from service-area reach summaries. |

The grid ratio table uses `results/srs_benchmark/manuscript_paired_ratios.csv`
and the SRS row uses `manuscript_regime_means.csv` in the same folder. These
summaries trace to the RDS identified in Chapter 3. The map's 0.946–0.950 coverage range pools over regimes. The notes name that averaging and give the 0.942–0.951 range across Chapter 3's separate design-by-regime cells. The ratio categories use paired intervals.

The power and participation results come from `a3_settings.csv`,
`a3_n80_summary.csv`, `a3_guidance_ratio_to_srs.csv`, and
`a3_translation_m_icc.csv` in
`application/results/methods_ext_2026-10/summaries_v2/`. The graph on slide 20
fixes ρ = 0.5 and ψ = 0.8β. Its error-ratio table averages two dependence
values, two spillover strengths, and four planning years.

The observed counts, rates, annual accuracy and reach use aggregate CSVs in
`application/results/real_sud_rev_20261002/exhibits/`. The worst-decile
ratios come from `results/allocation_risk/summary/surfaces10/downside_by_design.csv`.
The outlined background counts and external study claims retain their cited
published sources or the project-meeting account.

## Figures and departures

The grouped design examples, irregular-map examples, allocation-risk
distribution, and colleges-needed panel reuse the archived prelim's current
assets. The shared figures were generated by the existing presentation tools
and the methods-extension figure script. The inspected spillover schematic,
power plot and annual accuracy plot do not label treatment with τ or spillover
with γ. Slide formulas, text and notes use β for treatment, ψ for spillover, τ
for incidence and ρ for dependence. The two new tables are slide text computed
during render.

## Verification

Independent review reproduced the main grid, North Carolina, power, and
participation results. It identified two scope clarifications added to the
notes, separating the primary simulation from its tail refinement and
pooled coverage from regime-specific coverage.

RStudio Quarto rendered the deck without warnings. The HTML has 44 slide
sections and 24 embedded images. All 23 timing totals agree with the planned
19.75 minutes. The title, Outline, cards, take-home, limitations columns,
thank-you and backup use the SUDDEN theme and layout classes. The manuscript
exhibit test and the Chapter 3/manuscript consistency checks passed, including
the deliberate incorrect-number fixtures.

The in-app browser rejected the local reference HTML. Side-by-side visual
comparison and slide-by-slide 1920 × 1080 clipping and text-size checks
remain open.

## Open for review

The longest claim titles and the two-column model slide need a room-size
readability check. Confirm the participation results merit a separate slide
after rehearsal.
