# Codex prompt: fixed-budget treatment layout experiment

Paste everything below the line into Codex, run from `~/GithubProjects/SpatialCRT`.

---

Work in `projects/IncidenceDesign`. First create and switch to a new branch named `exp/fixed-budget-layout` and do all work there. Do not touch `main`, `projects/SpillSpatialDepSim` (read-only), the hashed production code in `code/`, or any existing results folder. Read `AGENTS.md` here and `../../AGENTS.md` first and follow their rules, including that no document or code header mentions Codex or Claude. Write new scripts as `code/33_fixed_budget_layout.R` (simulation) and `code/33_fixed_budget_layout_summary.R` (tables and one figure), with outputs in a new folder `results/fixed_budget_layout/`.

## Question

When the treatment budget is small, should treated colleges be spread apart or grouped? Dr. Lin asked this after the prelim practice talk. Existing evidence is only indirect: Isolation Buffer (treated units kept apart) matched SRS's MSE with 58 participating colleges under control-only spillover, was 2.3 times SRS's MSE with 29 colleges, and 6.2 times with 15. No comparison holds the number of treated colleges fixed and varies only the spatial arrangement.

My expectation, to test and not assume: spillover (ψ) is identified by variation in local treatment density, so fully spread layouts give too little exposure variation among controls, and a single contiguous block gives exposure that is mirror-correlated with treatment (hurting β under both-arms spillover). Layouts that mix dense and sparse areas should do best. Report whatever the simulation shows, including if this is wrong.

## Design of the experiment

Reuse the existing spatial setup, outcome model, estimator, and criteria rather than rewriting them: read `code/01_spatial_setup.R`, `code/03_designs.R`, `code/04_estimation.R`, `code/05_run_simulation.R`, and the definitions in `code/00_mathematical_specification.Rmd`. Source or call their functions; if a function must change, copy it into the new script instead of editing the original.

- Map: the 58-county North Carolina queen-contiguity map used in the NC application (find how `code/05_run_simulation.R` and the application code in `application/` load it). If that is too slow for a quick first pass, say so and start with the grid map.
- Model: Y = (I − ρW)⁻¹[βZ + ψS(Z) + τX + ε], queen row-standardized W. Same β, ψ, ρ, τ, and error variance as the NC refined runs; use ρ = 0 and 0.5. Run both spillover regimes: control only, S = (1 − Z)∘WZ, and both arms, S = WZ. Use the same fitted model and the same t-based 95% interval (SE × √(N/(N − p))) as the application runs.
- Treatment budget: exactly m treated colleges, m ∈ {15, 25} of 58 (about 26% and 43%).
- Layouts, each constrained to exactly m treated:
  1. Random: SRS with exactly m treated (reference).
  2. Spread: maximally dispersed (no two treated colleges adjacent when feasible; greedy or randomized independent-set construction, then fill to m by maximizing minimum distance to other treated colleges).
  3. Single block: one contiguous connected set of m colleges grown from a random seed county (also report the version seeded in the highest-incidence county).
  4. Several blocks: about 3 contiguous clusters of roughly m/3 colleges, separated.
  5. Saturation: the existing Incidence-Guided Saturation and Saturation Quadrants allocations, rescaled or constrained so the treated count equals m (document exactly how; if the existing design cannot hit m exactly, report the achieved count and flag the comparison as approximate).
  Where a layout is randomized (seed county, which colleges), draw a new allocation each replicate.
- Replicates: at least 500 allocations per layout and setting, with outcome noise redrawn per allocation (note: the existing refinement used R = 400 outcomes per allocation; keep total cost modest for a first pass, and write the number you actually used).
- Outcomes recorded per replicate: estimates and standard errors of β and ψ, the t-based interval cover/no-cover for β, and for ψ.
- Criteria in the summary: MSE of β̂ (and of ψ̂), ratio to the Random layout's MSE with a Monte Carlo interval, 95% coverage with its Monte Carlo error, and allocation risk (mean MSE over the worst 10% of sampled assignments, following `code/16_allocation_risk.R`). Also report, per layout, the spread of the number of treated neighbors among controls (mean, SD) and the correlation between treatment status and exposure, since these are the mechanism I am testing.

## Deliverables

1. The two scripts, runnable end to end with a documented command, plus a small smoke test mode (for example `SMOKE=1`) that runs in under a few minutes.
2. `results/fixed_budget_layout/` with the raw replicate CSV, a summary table CSV, and one figure (MSE ratio to Random by layout, faceted by m and regime; saved with the project's figure device conventions).
3. A short note `docs/fixed-budget-layout-note.md` (plain prose, no metaphors) with the setup actually run, the table of results, and what it supports or contradicts in the expectation above. State plainly what was run and what was not, any approximations (especially for the saturation layouts), and every warning or skipped replicate. Do not invent numbers; every number must come from a file in `results/fixed_budget_layout/`.
4. Commit only the files you created, in small commits on `exp/fixed-budget-layout`. Do not push and do not open a PR. Do not edit ROADMAP.md, AGENTS.md, or any chapter or manuscript.

## Checks before you report

- Each layout assigns exactly m treated colleges in every replicate (assert this).
- Random layout at m = 58 treated-fraction sanity check is not needed; instead confirm Random's MSE at m = 25 is in the same range as the existing SRS results for a comparable budget, if any exist, and say so.
- Fail loudly on any dropped replicate, singular fit, or non-converged model; report counts.
- Report the smoke-test results first and the full run's wall time, so I can decide whether to scale up.
