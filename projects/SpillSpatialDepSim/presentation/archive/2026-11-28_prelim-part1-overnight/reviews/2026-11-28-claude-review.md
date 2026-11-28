# Part I deck review (2026-11-28)

Author: Andrew Walther

Deck: `spillover_talk.qmd` at `dc6d3cb` (14 main slides, 16 backups, 19.0 minutes). Spec: `bios-dissertation/slides/prelim/notes/outlines/2026-11-27-part1-outline.md`; rules: "Shared structure (author decisions, 2026-11-27)" in `bios-dissertation/slides/prelim/OUTLINE.md`. The standalone conference copy `spillover_lin_talk.qmd` (`297a620`) is covered at the end.

What checks out: slide order, per-slide minutes, running totals and the 15 backup entries match the outline. The numbers re-derived from the saved results all match: I.7 (0.165 vs 0.304 at ρ = 0.01; 0.173 vs 0.262 at ρ = 0; 0.569 vs 0.573 at ψ = 0.8), I.8 maxima 1.03 and 0.19 read from `figures/bss_rank_among_srs.csv` in the setup chunk and checked with `stopifnot`, I.9 bias −0.496 and −0.349, I.10 57.1% and the 40.2%–60.3% range. The I.7 explanation agrees with the per-assignment check in `bios-dissertation/slides/prelim/notes/2026-11-28-overnight-build-summary.md` (22 assignments with an unexposed control at MSE 0.0006–0.0072, 48 fully exposed at 0.24–0.27). Every exhibit is a saved figure; no mention of corrections or earlier versions; no sentence-initial "Because", "whereas" or ", so". Codex's one open item (I.13 over the word guide) is settled by the author's request for more context on closing slides.

| Slide | Problem | Evidence | Fix | Level |
|---|---|---|---|---|
| I.7 | The script states the unexposed-control explanation without its size, and the 22/48 split is not computed in the deck. A committee member who asks "how many?" gets no number, and the claim rests on a check outside the deck. | `spillover_talk.qmd:224` "A smaller group had much lower error, and those were exactly the assignments that left at least one control unexposed." `tools/make_figures.R:438` checks only ρ = 0.01. | Compute in the setup chunk, from `load_results.R` and the rook-neighbor list, the count and MSE range of SRS assignments with an unexposed control at 2×4, control-only, ψ = 0.5, ρ = 0; `stopifnot` 22 and 48. Speak them inline: "22 of the 70 assignments left at least one control unexposed, with MSE from 0.0006 to 0.0072. The other 48 had MSE from 0.24 to 0.27." | SHOULD |
| I.9 | The notes give the BSS bias but do not connect it to I.7 and I.8: both checkerboards expose every control, which is why BSS has the higher mean without dependence. | `:255–257`. | Add: "Both checkerboards expose every control, and their bias of about −ψ accounts for most of their MSE without dependence." Compute bias² against MSE inline if the sentence uses numbers. | SHOULD |
| I.13 | Title is a label, not a claim; the claim is in the callout. | `:311` "Design guidance from the small-grid simulations". | Promote the callout to the title ("Which design had lower average error depended on the spillover regime") and drop the callout, or keep both if Andrew prefers the callout layout. | SHOULD |
| I.3 | SRS and BSS are not expanded on screen, and Part I is the first time the committee sees them. | `:142–143`; expansions only in notes (`:148`, `:150`). | "SRS (simple random sampling)" and "BSS (block stratified sampling)" on first use. | SHOULD |
| I.10 | Loose last sentence and a run of "The" openers. | `:275` five sentences, four starting "The"; `:277` "This is an example of the assignment risk that a mean alone misses." | "The mean does not show how large the error can be for a single assignment." Vary the openers in the figure walk-through. | SHOULD |
| I.8 | Four of five sentences in the first notes paragraph start with "The". | `:240`. | Vary the openers. | SHOULD |
| I.5 | "first" and "second" name no referent. | `:188` "The scales differ because the first model sums over neighbors and the second uses an average." | "The scales differ: the generating model sums over neighbors and the fitted model uses their average." | SHOULD |
| I.2 | The Miguel and Kremer result is stated as fewer worm infections; Chapter 2 states improved health and school attendance. | `:131`; Ch2 about lines 140–145. | Match the chapter wording, or confirm the infection wording against the original paper. | SHOULD |
| I-B2 to I-B15, I.5 | Chapter and file line references are in the spoken note text and will appear in the P4b script handout. | e.g. `:362` "Chapter 2, lines 407–422 and 793–806.", `:412`, `:425`, `:437`, `:447`, `:457`, `:467`, `:477`, `:487`, `:507`. | Move every source reference into an HTML comment. | SHOULD |
| I.1, I.7, I.10, I.11 | Scripts are short for their time (59–74 words per minute); the talk script is about 1,540 words for 19 minutes. | Word counts against `[time | running total]`. | Leave as figure time, or add one sentence of figure walk-through on I.7 and I.11. Andrew decides when he rehearses. | SHOULD |

## Standalone conference deck (`spillover_lin_talk.qmd`, P1e)

Codex built this deck overnight from the unrevised Part I. It has 14 main slides, 17 backups and 15.00 minutes; the agenda labels, the merged I.3/I.4 slide, the simulation design in the notes, and the 1.0-minute closing slides follow the outline variant.

| Slide | Problem | Evidence | Fix | Level |
|---|---|---|---|---|
| Title | The title differs from the outline variant ("Choosing Which Areas to Treat in Spatial Cluster Trials"). The build review says the paper title was requested. | `spillover_lin_talk.qmd:2`, `:97`; `reviews/2026-11-27-lin-conference-review.md:5`. | Andrew confirms which title (decision for Andrew). | SHOULD |
| Take-home | "Blocking excluded the highest-error assignments in the example we showed" is not scoped. | about `:315`. | Add the setting: "in the 2×4 example with dependence". | SHOULD |
| All | The Part I fixes above (I.3, I.5, I.7, I.9, I.10 and the notes cleanup) apply here where the slides are shared. | | Carry them over in the standalone stage of the revision run. | SHOULD |
