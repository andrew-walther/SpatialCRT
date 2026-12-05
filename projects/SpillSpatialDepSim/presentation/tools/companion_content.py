# ============================================================
# Script: companion_content.py
# Purpose: Hand-written context for the Part I prelim companion (read by build_companion.py).
# Author: Andrew Walther
# Created: 2026-12-05
# Dependencies: none
# ============================================================
"""Executive summary, figure guides, glossary, cross-cutting questions and number sources for Part I.

Every number below appears in the speaker notes of prelim-slides/part1_spillover.qmd or in
SOURCES with the file it comes from. Paths are relative to projects/SpillSpatialDepSim.
"""

TITLE = "Assigning Treatment in Spatial Cluster Randomized Trials\\\\with Spillover and Spatial Dependence\\\\\\large Part I of the Preliminary Examination"

INTRO = (r"\noindent This companion supports Part I of the preliminary talk, about 20 minutes of main "
         r"slides. Each slide below has a short guide to what is on it, the spoken script, and the "
         r"questions that may come up (the same answers sit below the line in the speaker notes). "
         r"The backup slides follow, each starting with the question it answers. Numbers are "
         r"sourced in the table at the end. Part I is the accepted \textit{BMC Medical Research "
         r"Methodology} paper plus the corrected 3$\times$3 and 3$\times$4 results.")

SUMMARY = """
Cluster randomized trials assign whole areas, such as judicial districts, to an intervention. When the
intervention can reach neighboring areas (spillover) and neighboring outcomes are related for other
reasons (spatial dependence), the rule for choosing which areas are treated can change estimation
error. Part I compares two balanced rules with one outcome model: simple random sampling (SRS) and
block stratified sampling (BSS), which keeps treated areas from sharing an edge.

- **Setting.** The spatial lag (SAR) model has intervention effect β, spillover effect ψ and spatial
  dependence ρ. Grids of 8, 9 and 12 clusters allow every balanced allocation to be enumerated (70,
  126 and 924). BSS keeps 2, 6 and 2 of them, and each is a checkerboard or a near-checkerboard.
- **Control-only spillover with spatial dependence.** BSS has the lower mean error on all three
  grids, and on the 2×4 grid it avoids the largest single-allocation errors (worst MSE 0.19 against
  2.39 for SRS at ψ = 0.5). At the largest spillover effect the means are nearly equal on the 2×4 and
  3×4 grids.
- **Without spatial dependence.** BSS has the higher mean error on the 2×4 grid (0.262 against 0.173
  at ψ = 0.5). Both BSS allocations expose every control, so the exposure indicator is z = 1 − x and the
  model identifies only β − ψ, a bias of about −ψ.
- **Spillover in both arms.** SRS has the lower mean error in every setting examined, although it
  contains allocations with errors well above either checkerboard.
- **Take-away.** The expected spillover mechanism should guide the rule. If spillover mainly reaches
  controls and outcomes are dependent, consider BSS within strata. If a study also needs the spillover
  effect, check that exposure varies among controls.
- **Limits.** Small regular grids, binary exposure, one neighbor structure, a limited set of ψ and ρ.
  Part II relaxes several of these. The 2×4 numbers are unchanged from the published paper. The
  3×3 and 3×4 numbers carry the post-publication correction.
- **Scale of ρ.** The generator uses a binary weight matrix and the fit uses the row-standardized one,
  so ρ = 0.01 in the generator is about 0.5 on the fitted scale. The published results are kept.
"""

# Figure guides, keyed by 1-based slide index (the section divider is slide 1).
GUIDE = {
    2: "A map of areas shaded by arm. Dark areas receive the program, light areas are controls, and arrows show how the program could reach across arms.",
    3: "Two panels. The spillover panel has a dark treated cluster with amber neighbors whose outcomes can change. The spatial dependence panel has no treatment and shows shading that is similar among neighbors.",
    4: "Cards summarizing the literature on spatial methods in cluster randomized trials (spatial variables and spatial models) and a card on the lack of design-stage guidance.",
    5: "Left map: North Carolina counties, judicial districts and the four judicial divisions (colors). Right map: the four managed care areas that would serve as strata in the second study.",
    6: "The two assignment rules, the three conditions that can change which rule does better, and the error measure.",
    7: "Three small grids with one navy reference cluster each. Amber clusters are its neighbors under rook, queen and distance-based rules.",
    8: "Two panels with the same assignment (navy treated, gray control). An amber circle marks a cluster exposed to spillover under control-only (left) and both-arms (right) mechanisms.",
    9: "One example allocation of each rule on each grid. BSS gives a checkerboard. The random draw happens to put treated clusters next to each other.",
    10: "The SAR equation with each term defined (α, x, β, z, ψ, ρ, W, ε) and a note that β and ψ cannot be separated if z is a function of x.",
    11: "A flowchart of the simulation: choose a scenario, enumerate allocations, run replications, compute bias, variance and MSE, then average across allocations. Cards list the values varied or fixed.",
    12: "Box plots of allocation-level MSE across ψ for the 2×4 grid under control-only spillover. The navy diamond is the BSS mean and the cross is the SRS mean. Left panel has spatial dependence, right panel does not. The vertical scales differ.",
    13: "The same layout under both-arms spillover. The BSS means match the previous slide because a checkerboard has the same exposure under either mechanism.",
    14: "Left: a checkerboard in which every control is exposed (z = 1 − x). Right: an allocation where some controls are unexposed, so z varies and ψ is estimable.",
    15: "One point per balanced allocation on the 2×4 grid, placed by MSE on a square-root axis. Dashed line is the SRS mean. Diamonds are the two BSS allocations. The inset shows the two largest-error allocations.",
    16: "The 31 judicial districts with the four divisions outlined in gold. Navy districts are intervention and light blue are control, in one possible BSS allocation within divisions.",
    17: "Three cards giving the guidance by spillover mechanism and what it means for the two proposed probation studies.",
    18: "Two columns, limitations and future work, with a pointer to Part II.",
}

GLOSSARY = [
    ("CRT", "Cluster randomized trial. Whole groups (here, areas) are assigned to an arm."),
    ("Spillover", "The effect of a neighboring cluster's treatment on a cluster's outcome."),
    ("Spatial dependence", "Similarity of neighboring outcomes with or without treatment. In the model it is ρ."),
    ("SAR (spatial lag) model", "A regression in which a cluster's outcome depends on the average outcome of its neighbors through ρ."),
    ("β", "The intervention effect, the quantity to estimate (true value 1.0 in the simulations)."),
    ("ψ", "The added effect on a cluster exposed to spillover (0.5 to 0.8 in the simulations)."),
    ("ρ", "Spatial dependence parameter (0 or 0.01 in the generator; about 0.5 on the fitted scale for 0.01)."),
    ("x and z", "x = 1 if a cluster is treated. z = 1 if it is exposed to spillover, meaning it has a treated neighbor under the mechanism in use."),
    ("Control-only spillover", "Only control clusters can be exposed."),
    ("Both-arms spillover", "Any cluster with a treated neighbor can be exposed, treated or not."),
    ("Rook, queen, distance neighbors", "Rook neighbors share an edge. Queen neighbors also share a corner. Distance neighbors fall within a set radius. Part I uses rook."),
    ("Balanced allocation", "An assignment with half the clusters (rounded down) treated: 70, 126 and 924 on the 2×4, 3×3 and 3×4 grids."),
    ("SRS", "Simple random sampling. Every balanced allocation is equally likely."),
    ("BSS", "Block stratified sampling. A uniform draw from balanced allocations in which no treated cluster borders another: 2, 6 and 2 allocations."),
    ("Checkerboard", "Treatment alternates across every shared edge. On a checkerboard every control is exposed, so z = 1 − x."),
    ("MSE, bias, variance", "Allocation-level error of the estimated β over replications: MSE = bias² + variance."),
    ("Allocation risk", "The error a trial inherits from the single allocation it draws, which the average can hide."),
    ("Row-standardized weights", "Each neighbor weight is one over the number of neighbors, so ρ multiplies the neighbors' average outcome."),
]

# (number, where used, source). Paths are relative to projects/SpillSpatialDepSim.
SOURCES = [
    ("70, 126 and 924 balanced allocations; 2, 6 and 2 BSS allocations",
     "Slides 9, 11 and backups", "code/SpatialSim_NC_DOC.Rmd, SpatialSim_3x3.Rmd, SpatialSim_3x4.Rmd (BSS indices {28,43}, {28,30,35,51,77,106}, {313,612}); results/beta_mse (one CSV per scenario)"),
    ("2×4, control-only, ψ = 0.5, ρ = 0.01: BSS mean 0.165, SRS mean 0.304; no dependence SRS 0.173, BSS 0.262; 22 and 48 allocations in the two exposure groups, MSE 0.24 to 0.27",
     "Slide 12", "results/beta_mse/beta_mse_results_TrtNoSpill_2x4_A02_B1_P05_R001.csv (dependence) and ..._R00.csv (none); TrtNoSpill is the control-only mechanism. Read through presentation/tools/load_results.R"),
    ("2×4, both arms, ψ = 0.5: SRS 0.095, BSS 0.165 (dependence); SRS 0.008, BSS 0.262 (none); largest SRS error 1.03, BSS 0.19",
     "Slide 13", "results/beta_mse/beta_mse_results_TrtSpill_2x4_A02_B1_P05_R001.csv and ..._R00.csv; TrtSpill is the both-arms mechanism. Read through presentation/tools/load_results.R"),
    ("3×4 checkerboard bias −0.463 at ψ = 0.5 without dependence; mean bias −0.349 (BSS) and −0.270 (SRS) on the 2×4 grid at ψ = 0.5 with dependence; bias −ψ is 50% to 80% of β",
     "Slide 14 and backups", "results/beta_mse (bias column); presentation/tools/load_results.R"),
    ("39 of 70 above the worse BSS allocation; worst 2.39, about 13 times BSS; 28 below the lower BSS error 0.14 (19 leave one control unexposed, 9 expose all four)",
     "Slide 15 and backups", "presentation/figures/followup_allocations.csv and followup_allocation_tiers.csv, made by presentation/tools/make_part1_followup_figures.R from results/beta_mse"),
    ("Worst MSE on the other grids at ψ = 0.5 with dependence: 0.50 (BSS) against 1.20 (SRS) on 3×3; 0.18 against 2.57 on 3×4",
     "Slide 17 backups", "review/results/beta_mse_TrtNoSpill_fixed/beta_mse_results_TrtNoSpill_3x3_A02_B1_P05_R001.csv and ..._3x4_... (corrected control-only files, recomputed 2026-12-05 as the maximum over the BSS and over all allocations)"),
    ("31 judicial districts, 4 divisions",
     "Slide 16", "data/NC_Judicial_District_Assignments.csv; BSS map hard-coded in code/NCTrtMaps.Rmd"),
    ("13 trials in 10 papers used spatial methods, usually as a supplementary analysis",
     "Slide 4", "Jarvis et al. (2017), doi:10.1186/s12982-017-0066-2 (abstract)"),
    ("ρ = 0.01 in the generator is about 0.5 on the fitted scale (median ρ̂ about 0.50)",
     "Slide 10 questions, weight-scale backup", "review/notes/2026-10-28-rho-scale-note.md"),
]

CROSS = [
    ("Why does BSS help with spatial dependence but not without it?",
     "A checkerboard has z = 1 − x in both settings, so the bias is about −ψ either way. Without dependence that bias is nearly all of the BSS error. With dependence the BSS mean is lower mainly because its two allocations avoid the large-error allocations that SRS can draw, not because it is less biased."),
    ("Does BSS ever beat SRS when spillover reaches both arms?",
     "Not in any setting examined. SRS had the lower mean error everywhere with both-arms spillover."),
    ("Is the 3×3 and 3×4 result the published one?",
     "No. A post-publication check found two errors in the published 3×3 and 3×4 comparisons. The corrected reruns are in the review folder and the corrected Chapter 2 uses them. The 2×4 results were unaffected."),
    ("What does ρ = 0.01 mean?",
     "It is the value in the data generator, which uses a binary weight matrix with 40 to 60 neighbors per subject. The model is fit with the row-standardized weights, where the same dependence corresponds to about 0.5. The published results are kept as they are, and the weight-scale backup explains the difference."),
    ("Why not add an unexposed control to a BSS design?",
     "That is a reasonable design change. On a regular grid it breaks the pattern that defines BSS, and the comparison here is between two fixed rules. A trial that needs the spillover effect should keep some controls unexposed."),
    ("Can you run a randomization test with BSS?",
     "Only coarsely. BSS has 2, 6 and 2 allocations on the three grids, so the reference distribution for a randomization test is coarse (see the backup slide). The analysis conditions on the realized allocation and uses the spatial lag likelihood."),
    ("How do these results apply to the North Carolina probation studies?",
     "The map is irregular and larger than the grids, so the grids give direction rather than a prediction. If spillover mainly reaches controls and outcomes are dependent, BSS within divisions is worth considering. Part II studies irregular maps and unequal incidence."),
    ("Why only SRS and BSS?",
     "They are the two rules that apply on any grid with one balanced draw. Buffer zones and other designs are listed as future work, and Part II compares several more systematic designs."),
]
