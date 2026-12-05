#!/usr/bin/env python3
# ============================================================
# Script: companion_content.py
# Purpose: Hand-written context for the Part II prelim companion (summary, figure guides,
#          glossary, questions beyond the slides, number sources), read by build_companion.py.
# Author: Andrew Walther
# Created: 2026-12-05
# Dependencies: none (data only)
# ============================================================
"""Content module for build_companion.py (same folder).

GUIDE keys are 1-based slide numbers counting the Part II divider as slide 1 (idx + 1 from
build_notes_view.parse_slides()). Every number in this file appears in the deck's speaker
notes or is traced in SOURCES to a results file or to Chapter 3. Paths in SOURCES are relative
to ~/GithubProjects/SpatialCRT/projects/IncidenceDesign unless they name another repository.
"""

TITLE = r"Sampling Design for Spatial Cluster Randomized Trials\\Under Heterogeneous Incidence"

INTRO = (
    r"\noindent This companion supports Part II of the oral preliminary examination. The speaker "
    r"notes plan Part II at about 15.5 minutes, within a talk of about 60 minutes across three parts. "
    r"Each main slide below has a short guide to what is on it, the spoken script, and the questions "
    r"that may come up (the same answers sit below the line in the speaker notes). The backup slides "
    r"follow with their question-first notes. The last sections give questions beyond the slides, a "
    r"glossary, and the source of every number in the hand-written text. In Part II the community "
    r"colleges are the clusters, and the two words are used interchangeably."
)

SUMMARY = """
A statewide trial would extend a sudden unexpected death (SUD) prevention program, taught to
healthcare professionals through community colleges, from a pilot at Lenoir Community College to
other colleges in North Carolina. Part II asks which colleges should receive the program and how
past SUD incidence should guide that choice. The outcome is a trainee education score, and
professionals can share what they learn with untreated colleges, which means spillover is possible.

- **Model.** A spatial lag model with treatment (β), proportional spillover exposure (ψ), an
  incidence term (τ) and spatial dependence (ρ), with queen neighbors. β is estimated by maximum
  likelihood. Spillover reaches either control clusters only or both arms. Designs are judged by
  mean squared error (MSE), coverage of an adjusted *t* interval, and the worst-decile error across
  assignments, each relative to simple random sampling (SRS).
- **Grid study.** On a 10×10 grid of 100 clusters, incidence-guided saturation had 36.9% lower MSE
  than SRS under control-only spillover and 8.3% higher MSE under both-arms spillover. No design was
  detectably better than SRS under both arms. Its worst-decile error was 0.55 times that of SRS under
  control-only spillover.
- **North Carolina case study.** The clusters are 58 community college service areas built from the
  100 counties, with 23,523 presumed SUD deaths in 2018 to 2021 guiding assignment. With all 58
  colleges participating, guided saturation had 21.1% to 29.9% lower MSE than SRS across years under
  control-only spillover (26% pooled), and its worst-decile error was 0.68 times that of SRS. Under
  both arms it was close to SRS.
- **Power and participation.** Under both arms at β = 1, most designs needed 35 to 37 colleges for 80%
  power. Under control-only spillover no design reached 80% power at β = 1, and at β = 1.5 guided
  saturation needed 28 colleges and SRS needed 32. The error advantage of guided saturation fell from
  22% with all 58 colleges to 1% with 20.
- **Guidance.** When most colleges participate and spillover reaches mainly controls, consider the two
  saturation designs first. When spillover reaches both arms, SRS and the saturation designs are both
  reasonable. Saturation Quadrants, which uses the same treatment shares in random order, performed
  about as well, which suggests the saturation structure accounts for most of the gain.
- **Limits.** The primary fit includes the true spillover form, historical incidence is held fixed,
  and the education endpoint has no observed data yet. The endpoint, the spillover mechanism and the
  trial size are left to the investigators.
"""

# Figure guides: what is on the slide and how to read it (no numbers beyond the notes).
GUIDE = {
    1: "Section divider for Part II. The subtitle states the topic, sampling designs when incidence varies across space.",
    2: "The left column gives the national SUD definition, incidence and burden estimates, with their published sources. The right column has three cards for North Carolina, giving the four-year death count, the statewide rate in the first and last year, and the rural and urban difference.",
    3: "The flow across the top runs from the problem, to the Lenoir Community College pilot, to the statewide trial, to the assignment question. The banner states the research question. The bullets give the cluster unit, the possibility of spillover and the planned outcome.",
    4: "The left card lists what Part I studied. The right card lists what Part II changes, namely heterogeneous incidence with a τ term, six candidate designs, a larger grid and the North Carolina map, two added criteria, proportional exposure and queen neighbors.",
    5: "The map colors and numbers each county by the community college whose service area it belongs to, and the legend names the colleges. Hatched counties are the two shared with Roanoke-Chowan's network. The right column explains how counties became service areas and how neighbors are defined.",
    6: "The equation labels the four parts of the outcome model, spatial dependence, treatment, spillover and incidence. The line below gives the spillover exposure under control only and under both arms. The table defines each symbol, and the note under it maps Part I notation to Part II.",
    7: "Three cards define the criteria. MSE averages the squared error of the treatment estimate. Coverage uses an adjusted *t* interval. Allocation risk averages the worst tenth of the assignment-specific expected squared errors m(a). The banner defines SRS and the ratio to SRS.",
    8: "One example assignment per design on the 10×10 grid, with blue cells treated. Columns group the designs as incidence-guided, balance and separation, and the last column shows an incidence surface and SRS for reference. Quadrant lines and the 80, 60, 40 and 20 percent labels mark the guided saturation regions.",
    9: "The table gives each design's MSE divided by the SRS MSE, under control-only spillover and both-arms spillover. Blue cells are detectably lower than SRS, orange cells detectably higher, and grey cells include 1 in their interval. The bottom row gives the SRS MSE itself. The cards on the right summarize each regime.",
    10: "One row per design and one panel per spillover regime. Each box plot shows the expected error of sampled assignments relative to the average SRS assignment, on a log scale, with the circle at the mean and the dashed line at 1. The outlined box marks guided saturation under control-only spillover.",
    11: "The flow chart starts from all North Carolina deaths in 2018 to 2021 and applies the age, place-of-death, manner-of-death and cancer exclusions to reach the presumed SUD count. The cards name the validated algorithm and give the final count, person-years and rate.",
    12: "Panel A maps the pooled SUD rate for each service area. Panel B shows the four fixed regions used by the saturation designs. Panel C repeats the rate map for each year on the same color scale as panel A.",
    13: "A heat map of each design's MSE relative to SRS, by year and pooled over the four years, with control only on the left and both arms on the right. Blue cells are below 1 and orange cells above 1. The outlined row is guided saturation under control-only spillover.",
    14: "The same allocation-risk display as the grid slide, now on the North Carolina map. Each box plot shows assignment-specific error relative to the average SRS assignment. Designs with only one possible assignment appear as a single point.",
    15: "Bars give the number of participating colleges needed for 80 percent power, averaged over the four planning years, with whiskers for the range. The left panel is both arms at β = 1 and the right panel is control only at β = 1.5. Light bars drawn at 58 mark designs that missed 80 percent power in at least one year, and the parentheses count those years.",
    16: "Power curves by the number of participating colleges for SRS, Saturation Quadrants and guided saturation, under each spillover regime and two effect sizes. Bands show the range across years and the dashed line marks 80 percent power. The table gives guided saturation's error advantage over SRS at four participation levels under control-only spillover.",
    17: "The banner gives the main recommendation. The left card collects the control-only results for guided saturation on the grid and in North Carolina, and the right card gives the both-arms conclusion.",
    18: "The left column gives three limitations of the study, and the right column gives the decisions left to the investigators. The note at the bottom lists the sensitivity analyses under which the guidance largely held.",
}

GLOSSARY = [
    ("SUD", "Sudden unexpected death, an unexpected natural death outside the hospital in a working-age adult."),
    ("Cluster, college, service area", "The unit of assignment. In the case study each of the 58 community colleges serves a set of counties, and that service area is one cluster."),
    ("Spatial lag model (SAR lag)", "Y = $(\\mathbf{I}-\\rho\\mathbf{W})^{-1}$[βZ + ψS(Z) + τX + ε]. The spatial multiplier $(\\mathbf{I}-\\rho\\mathbf{W})^{-1}$ passes changes in one cluster's outcome to its neighbors and onward."),
    ("β", "Treatment effect coefficient, the quantity of interest. It is the effect of a cluster's own treatment before outcomes spread between neighbors, in units of the noise standard deviation."),
    ("ψ", "Spillover effect coefficient, which scales a cluster's exposure to treated neighbors."),
    ("ρ", "Spatial dependence parameter, defined with row-standardized weights. Zero means independence."),
    ("τ", "Incidence effect coefficient, the change in the outcome from the lowest to the highest scaled incidence, before spatial spread."),
    ("W, row-standardized queen weights", "Each row gives equal weight to a cluster's neighbors and sums to one. Queen neighbors share an edge or a corner. Rook neighbors share only an edge."),
    ("S(Z), spillover exposure", "Under both arms, S(Z) = WZ, the share of a cluster's neighbors that are treated. Under control only, S(Z) = (1 − Z) × WZ, element by element, which is zero for treated clusters."),
    ("Control-only and both-arms spillover", "Under control-only spillover only untreated clusters gain from treated neighbors. Under both-arms spillover treated clusters can also gain."),
    ("SRS", "Simple random sampling, which treats a random half of the clusters. It is the benchmark, and results are reported as ratios to SRS."),
    ("MSE", "Mean squared error of the treatment estimate, E[($\\hat\\beta$ − β)²], averaged over simulated trials."),
    ("Adjusted t interval", "$\\hat\\beta$ ± t(0.975, N − p) × SE × √(N/(N − p)), where N is the number of clusters and p counts the fitted coefficients including the intercept and ρ."),
    ("m(a), assignment-specific error", "The expected squared error of the treatment estimate if assignment a were the one realized, averaged over outcome noise."),
    ("Worst-decile error", "The mean of m(a) over the worst 10 percent of sampled assignments, the allocation-risk criterion."),
    ("Incidence-Guided Saturation (guided saturation)", "Divide the clusters into four regions, rank the regions by mean incidence, and treat 80, 60, 40 and 20 percent of the clusters from the highest-incidence region to the lowest."),
    ("Saturation Quadrants", "The same four treatment shares assigned to the regions in random order, without reference to incidence."),
    ("Balanced Quartiles", "Divide the clusters into four incidence strata and treat half of each."),
    ("High Incidence Focus", "Treat the clusters above the median incidence rate. It gives one fixed assignment apart from tie-breaking."),
    ("2×2 Blocking", "Randomly treat half of the clusters in each 2×2 block on the grid, or in each group of nearby clusters on the North Carolina map."),
    ("Isolation Buffer", "Draw clusters one at a time at random from those neither treated nor adjacent to a treated cluster, until none remain."),
    ("Checkerboard", "Alternate treated and control clusters. On the North Carolina map it becomes a greedy alternation on the college adjacency graph."),
    ("Oracle fit", "The primary fitted model, which includes the true spillover exposure term. Its results are a best case for each design."),
    ("CAR model", "Conditional autoregressive model, which places spatial dependence in the errors and fits the mean without a spatial multiplier."),
]



def _breakable(text):
    """Let LaTeX break long file paths after each slash (raw TeX passes through pandoc)."""
    return text.replace("/", "/\\allowbreak{}")


# (numbers, where used, source). Deck setup chunk = the deck-numbers R chunk at the top of
# presentation/prelim-slides/part2_incidence.qmd (lines 23-150), which reads the files named.
SOURCES = [
    ("About 15.5 minutes of planned time for Part II",
     "Introduction", "speaker-note timing markers in presentation/prelim-slides/part2_incidence.qmd (last main slide, running 15.5)"),
    ("About 60 minutes of talk across three parts",
     "Introduction", "~/GithubProjects/bios-dissertation/slides/prelim/README.md, lines 48 and 63"),
    ("23,523 presumed SUD deaths; 25,594,321 person-years; 58 colleges; 100 counties; four planning years",
     "Summary, slides 2, 5, 11", "application/results/real_sud_rev_20261002/exhibits/observed_cluster_inputs.csv (sums of the annual rows; checked 2026-12-05), deck setup chunk lines 28–44; Chapter 3 (paper/thesis_chapter/Thesis_Chapter.qmd) line 380"),
    ("Grid MSE ratios 0.63 (control only; 36.9% lower, interval 34.5 to 39.2% lower) and 1.08 (both arms; 8.3% higher)",
     "Summary, slides 9 and 17", "results/srs_benchmark/manuscript_paired_ratios.csv, Incidence-Guided Saturation Quadrants rows (Ratio 0.631, 1.083); Chapter 3 line 285"),
    ("Worst-decile ratios 0.55 (grid, control only), 1.07 (grid, both arms), 0.68 (North Carolina, control only), 0.93 (North Carolina, both arms)",
     "Summary, slides 10, 14, 17", "results/allocation_risk/summary/surfaces10/downside_by_design.csv, Design_ID 8, column Worst10_Ratio_SRS (0.552, 1.071, 0.679, 0.934); Chapter 3 line 531"),
    ("North Carolina MSE 21.1% to 29.9% lower across years and 26% pooled (control only)",
     "Summary, slides 13 and 17", "application/results/real_sud_rev_20261002/exhibits/yearly_primary_design_means.csv, Design_ID 8, control_only (ratios 0.789, 0.701, 0.716, 0.771)"),
    ("Colleges for 80% power: 35 to 37 (both arms, β = 1); 28 (guided saturation) and 32 (SRS) at β = 1.5 under control only; power 51.8% (SRS) and 63.3% (guided saturation) at β = 1 with 58 colleges",
     "Summary, slides 15 and 17", "application/results/methods_ext_2026-10/summaries_v2/a3_n80_summary.csv (N80_Tdf_Mean 27.25 and 31.12, rounded up) and a3_settings.csv, via the deck setup chunk lines 55–63 and 142–149"),
    ("Error advantage 22%, 9%, 5% and 1% with 58, 40, 29 and 20 colleges",
     "Summary, slide 16", "application/results/methods_ext_2026-10/summaries_v2/a3_guidance_ratio_to_srs.csv, Design_ID 8, control_only, random volunteering; Chapter 3 line 601"),
    ("Grid size 10×10 (100 clusters), 25 assignments for each of 10 incidence surfaces (250 fits per scenario)",
     "Summary, questions beyond the slides", "Chapter 3 line 164"),
    ("Mean MSE 0.091 (guided saturation) and 0.090 (Saturation Quadrants), pooled over regimes",
     "Questions beyond the slides", "Chapter 3 lines 283 and 922; Saturation Quadrants backup notes"),
    ("Professionals scaled with college population lowered power by about 0.1 for every design",
     "Questions beyond the slides", "Chapter 3 line 617"),
    ("Every Poisson cluster had a population of 100,000; base rate 35 per 100,000",
     "Questions beyond the slides", "Chapter 3 lines 617 and 623"),
    ("5,120 validation fits; agreement with lagsarlm within $9.7\\times10^{-8}$ in $\\hat\\beta$",
     "Questions beyond the slides", "Chapter 3 line 148"),
]

SOURCES = [(num, where, _breakable(src)) for num, where, src in SOURCES]

CROSS = [
    ("What exactly is β, and is it the effect a trial would report?",
     "β is the coefficient on a cluster's own treatment, in noise standard deviations, before the spatial multiplier $(\\mathbf{I}-\\rho\\mathbf{W})^{-1}$ spreads the change to neighbors. The design comparison is about estimating β under the spatial lag model. A trial could define a marginal contrast for its policy question and derive it from the fitted model, but the study did not evaluate how accurately the designs estimate that contrast."),
    ("Why do the saturation designs help only when spillover reaches controls?",
     "To estimate β the fit has to separate a cluster's own treatment from its spillover exposure. Under control-only spillover the exposure is the treated-neighbor share WZ multiplied by 1 − Z, which means only variation in the treated-neighbor share among controls separates ψ from β. Saturation designs vary the treated share across regions, which gives controls a range of exposures. Checkerboard and 2×2 Blocking give controls more similar exposure."),
    ("Why fit the spatial lag model by maximum likelihood with your own code?",
     "The code computes the same estimator as lagsarlm in spatialreg with the eigenvalue method, at a small fraction of the computing time. On 5,120 validation fits it agreed with lagsarlm within $9.7\\times10^{-8}$ in $\\hat\\beta$, and a sample of the full simulation was refit with lagsarlm as a check."),
    ("How does Part II connect to Part I?",
     "Part I compared block stratified sampling with SRS on small rook grids. Part II keeps the spatial lag framework and the two criteria, average error and the error of the worst allocations, and adds incidence, more designs, a larger grid and an irregular map. Under rook neighbors a strict checkerboard makes treatment and spillover collinear, which means its treatment coefficient estimates β − ψ. Part II uses queen neighbors as primary for that reason."),
    ("Is incidence guidance worth using if Saturation Quadrants does as well?",
     "Their pooled MSE was 0.091 for guided saturation and 0.090 for Saturation Quadrants, and the comparison did not establish equivalence. Incidence guidance lets a trial put its highest treatment shares in the highest-incidence regions with little or no loss of accuracy. How much it redirects depends on how much the regions differ, which is little on the North Carolina map."),
    ("What if the planning incidence is measured with error or changes before the trial?",
     "The grid study used the same incidence surface for the designs, the generator and the fit, and the case study holds historical rates fixed. Measurement error in planning incidence and change between planning and implementation were not studied. They would affect the designs that rank by incidence and the incidence adjustment."),
    ("Do unequal college populations matter?",
     "In the grid Poisson mechanism every cluster had a population of 100,000. The case study uses observed populations. Letting the number of trained professionals grow with college population lowered power by about 0.1 for every design and changed no design's relative standing."),
    ("Why does the grid use 35 per 100,000 when North Carolina shows about 92?",
     "The grid is a general design study, and its base rate comes from published national estimates. In the Poisson mechanism the base rate matters only through the spatial pattern of the rank-scaled rates and the number of ties. The case study uses the observed North Carolina rates directly."),
    ("What would change if the trial outcome were SUD incidence?",
     "Designing for a reduction in SUD incidence would need a count outcome model, which this study does not have. The education score is an intermediate outcome, and the simulated outcomes give no evidence about whether education reduces SUD."),
    ("What is the next step for the study before randomization?",
     "Specify the education endpoint, the eligible professionals, the budget and a plausible spillover network, then check interval calibration for that protocol. Open extensions are spillover terms of the wrong form, planning incidence with error, effect heterogeneity and other graph geometries."),
]
