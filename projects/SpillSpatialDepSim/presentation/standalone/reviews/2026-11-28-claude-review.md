<!-- Author: Andrew Walther. Review of the standalone build (commit 5d5afcf), 2026-11-28. -->

## Verification notes (added after the review)

- MUST-FIX 2 agrees with the I.7 split the deck already computes: the 48 assignments with every control exposed have MSE 0.24–0.27, close to ψ² = 0.25 at ψ = 0.5. Where to state the aliasing (before S14, on S21/S22) is a presentation decision for Andrew.
- The weight-scale point (generating versus fitted weights; question bank P1-Q14; Chapter 2's "throughout") touches a Chapter 2 claim and is held for Andrew. Project 1 analysis and manuscript stay read-only.

# Review: Part I standalone deck (spillover_talk.qmd), 2026-11-28

Deck: `SpatialCRT/projects/SpillSpatialDepSim/presentation/standalone/spillover_talk.qmd` (816 lines, 24 main + 14 backup).
Checked against: OUTLINE.md standalone-first rules, the Part I map (author decisions), corrected Chapter 2 qmd, `figures/bss_rank_among_srs.csv`, the question bank, the conference deck, and the SUDDEN deck. All 38 screenshots viewed. Read-only review; nothing edited.

"Sn" = slide number; "L" = qmd line of the slide header.

## MUST-FIX

1. **The script supports about 13 minutes, not 24.5.** Spoken notes total about 1,660 words across the 24 main slides, about 68 words per allotted minute. SUDDEN's verbatim script runs at 154 words per minute (3,088 words for 20 min). Either the time stamps are inflated or most figure-reading is unscripted. Thin slides: S2 (20 words for 0.5 min), S6 (44/1.0), S9 (46/1.0), S10 (51/1.25), S11 (61/1.5), S23 (54/1.25). S21 runs the other way (156 words for 1.25 min). **Fix:** write a full spoken script at about 140 to 150 wpm on every main slide. Each results figure needs "how to read this" sentences (axes, markers, panels), as SUDDEN does. Then re-time against the script; do not keep the planned allocations as they stand.

2. **The take-home and guidance omit the fact that BSS's estimate is aliased.** On the 2×4 and 3×4 grids every BSS assignment exposes every control. That makes β̂ ≈ β − ψ (Chapter 2: "β and ψ are not separately identifiable, and β̂ absorbs the spillover effect"). The deck says so only on S16, and only *after* S14 tells the audience that BSS wins. S21 (L558) and S22 (L572) then recommend BSS under control-only spillover without the caveat; it survives only in S21's notes. A listener new to spatial CRTs would leave believing BSS gives a better estimate of the intervention effect. **Fix:**
   - Move S16 (aliasing) before S14, right after S13. Results can then be read with that fact in mind.
   - Add a line to the S22 Controls-only card: "BSS assignments on these grids expose every control: β̂ estimates β − ψ."
   - Make S21 slide text, not a text image (see SHOULD-FIX 6). Give it a third row: "If ψ must be estimated: check that exposure varies among controls before restricting assignments."

3. **S17 (L486) states no scenario, and its title is false outside that scenario.** The slide shows the 2×4 grid, control-only spillover, ψ = 0.5, ρ = 0.01, but nothing on screen says so. Without dependence the opposite holds: at ψ = 0.5, ρ = 0, the worst SRS assignment *is* a checkerboard (BSS_max = SRS_max = 0.268, rank CSV). **Fix:**
   - Title: "With dependence, BSS avoided the largest errors on the 2×4 grid".
   - Add `<p class="fig-note">2×4 grid, control-only spillover, ψ = 0.5, ρ = 0.01. Each dot is one assignment; square-root axis.</p>`.
   - Show the two worst-case numbers as `big-stat` cards: `<span class="big-stat">2.39</span><br/>worst SRS assignment` and `<span class="big-stat">0.19</span><br/>worst BSS assignment`. Plain 32 px text in a card is not the SUDDEN pattern.

## SHOULD-FIX

### Accuracy and scope

4. **The weight-scale mismatch is shown but never named as a limitation.**
   - S12 (L383) tells a general audience that generation and fitting use different weight scales, without saying why it matters.
   - The question bank (P1-Q14) says a small rerun with matched (row-normalized) generating weights "did not show a BSS advantage". That is the headline result of S14 and S22.
   - Chapter 2 (lines ~546–550) says row-normalized weights are used "throughout", which conflicts with S12. A committee member who read the chapter will notice.
   - **Fix, for Andrew to decide:**
     - Add a Limitations bullet on S23: "Generating weights are binary; fitted weights are row-normalized".
     - Keep the Q14 answer in the S12 notes.
     - Put the key number on S12: `<p class="fig-note">Generating ρ = 0.01 on binary subject weights; median fitted ρ̂ = 0.50 on the row-normalized scale (2×4, control-only).</p>`.
     - Alternatively, move S12 to backup now (the prelim trim already plans this).
     - Separately, flag the chapter sentence for correction.

5. **The S22 Controls-only card (L580) says "BSS had lower average error with dependence".** At ψ = 0.8 the margins are very small: 2×4 BSS 0.569 vs SRS 0.573, and 3×4 BSS 0.472 vs SRS 0.480. Suggested card text: "With dependence, BSS had lower average error on all three grids (nearly equal at ψ = 0.8 on 2×4 and 3×4). Without dependence, the comparison varied by grid."

6. **S21 (L558), `fig_design_guidance.png`, is a picture of text.** The rules say cards and tables of text are slide text. The image also leaves the bottom 45% of the slide empty and repeats S22. **Fix:** replace it with three cards that state what this talk adds for the probation trials:
   - Spillover mainly into controls, with shared courts and providers → BSS within divisions.
   - Spillover into both arms → SRS.
   - ψ of interest → check exposure varies among controls.

   Keep S22 as the general take-home.

7. **S20 (L543) shows treated districts sharing borders, without explanation.** For example, 19A/19B and 12/13 are both treated, right after S10 says "BSS keeps treated clusters apart". Chapter 2 calls this map a "best-effort block stratification". **Fix:** replace the plain caption line (L546) with `<p class="fig-note">Best-effort block stratification within the four judicial divisions: same-arm districts share as few borders as the irregular map allows.</p>`.

8. **"Checkerboard" wording on 3×3 carves out an exception.** The author rule is that all BSS designs are checkerboards, and on 3×3 they are near-checkerboards.
   - Backup S27 notes (L689) say "The strict checkerboard exposes every control. The other near-checkerboards leave a control unexposed." Replace with: "One of the six 3×3 BSS assignments exposes every control; the other five leave at least one control unexposed."
   - S10 notes (L353) say "The rectangular grids alternate treatment and control. On the three-by-three grid the extra control allows adjoining controls." Replace with: "Every BSS assignment is a checkerboard; on the three-by-three grid, with nine clusters, they are near-checkerboards with one extra control."

### Story, redundancy, format

9. **S10 and S13 show the same counts.** The S10 cards (L330) give 70/2, 126/6, 924/2, and S13's `fig_simulation_design.png` is a table of the same counts. Backup S31 repeats them a third time. **Fix:**
   - S10 cards become `big-stat`s: "70 → 2", "126 → 6", "924 → 2" ("SRS-eligible → BSS assignments"). This also removes the awkward "2 / BSS assignments" wrap.
   - S13 shows `fig_simulation_algorithm.png` (now backup S25) with the parameter cards, and S25 moves back to backup or is cut.

10. **S22 title and take-home box say the same sentence twice** (L572, L574). SUDDEN uses a claim title plus a different box sentence. Suggested title: "Match the assignment rule to where spillover is expected to reach".

11. **Results slides S14 and S15 (L429, L449) do not follow the SUDDEN results pattern.**
    - The line "2×4 grid at ψ = 0.5." is a bare paragraph, which is ambiguous because the plot spans ψ = 0.5–0.8. The ρ labels have no spaces ("ρ=0.01").
    - Replace with `<p class="fig-note">Boxes: SRS assignments; ◆ BSS mean; × SRS mean. Panels use different vertical scales. Numbers below: ψ = 0.5.</p>` and bullets such as "With dependence (ρ = 0.01): BSS **0.165**, SRS 0.304".
    - S14: put the 22/48 split on screen, since the ρ = 0 panel cannot be read without it. Suggested fig-note: "Without dependence: 22 of 70 assignments leave a control unexposed (MSE ≤ 0.007); the other 48, both BSS among them, have MSE 0.24–0.27."
    - S15: one fig-note line would explain why the BSS diamonds are identical to S14's: "Checkerboards have no treated neighbors, so BSS data are the same under both regimes."

12. **S11 (L358) never names the target estimand.** The bullets repeat the underbrace labels, and the lower 45% of the slide is empty. Replace the bullets with cards:
    - "β: intervention effect (the target)"
    - "ψ: spillover effect on exposed clusters (z = 1)"
    - "ρ, w_ij: neighbors' outcomes enter each cluster's outcome; fitted weights average over rook neighbors"

13. **Several slides leave large empty areas** (bottom 40–60%): S5 (L210), S7 (L269), S11, S21, S22, S23, and backups S30, S32, S33, S34, S37, S38.
    - S5 is much thinner than SUDDEN's equivalent slide 6. Use SUDDEN's two-column "After the trial (analysis)" / "Before the trial (design)" pattern, with one card stating what this study adds.
    - S7: merge into S5 as its closing card, or add the three conditions varied (spillover regime, ψ, ρ) as a third card.

14. **Backup S29 (L704) is the same image as main S17.** Either cut it or replace it with the ρ = 0 version, which supports its title better. At ρ = 0 the BSS assignments are among the worst.

15. **Backup S31 (L729): title and content do not match.** The title is about randomization-test resolution, but the slide shows a count table and a rank list. Either retitle it "Backup · Two to six BSS assignments limit randomization tests", or add a card: "Smallest attainable randomization p-value: 1/2 on 2×4 and 3×4; 1/6 on 3×3". That value is computed from the counts; say so in the notes.

16. **The wording drifts across slides and figures:**
    - "control-only" (S14, S16 titles), "controls-only" (S22 bullet, S23), "Controls only" (S22 card), and "Control Clusters Only" / "Control & Intervention Clusters" (figures S9, S18, S19, S27, S28).
    - "assignment" on slides vs "allocation" in figures and backup titles (S14 legend, S16 panel title, S18 legend, S25, S31).
    - Pick one wording ("Controls only" / "Both arms", "assignment") and regenerate the figure labels in `tools/make_figures.R`.

17. **Visual defects:**
    - S20: the "Division 3" label box hides the labels of districts 18 and 21, and "Division 4" hides 24. Move the labels.
    - S8 (`fig_neighbor_definitions.png`): pure #FF0000 and #0000FF clash with the deck palette. Red also means "focal cluster" here but "intervention" on S20, and S6 uses red and blue for divisions 2 and 4. Recolor S8 in navy/amber like S3 and S4. Add a fig-note: "We use edge (rook) neighbors."
    - S26 (`fig_full_results.png`): table text is about 14 px, illegible from the room even for a backup. Split it by grid, or show only the 2×4 table and keep the full table in the companion.
    - S36: county labels are about 11 px. Acceptable as a backup map, but the legend carries the slide.
    - S10: the figure fills about 40% of the slide width. Raise max-height, or crop the whitespace in the PNG.

18. **Images use long inline `style=` strings instead of SUDDEN's `class="fig-full"` plus `max-height`.** That is a new convention. Use `<img class="fig-full" style="max-height: 560px;" ...>` as SUDDEN does.

### Theme paths (item C)

19. **The theme paths resolve, but the setup is fragile.**
    - From `standalone/`, `../theme/` → `SpillSpatialDepSim/presentation/theme/`. Its `unc-gillings.css`, `prelim-overrides.css` and `footer-part.html` are byte-identical to IncidenceDesign's.
    - `../../../IncidenceDesign/presentation/theme/deck.css` resolves to the SUDDEN deck.css. Every class the deck uses (`cards`, `take-home`, `big-stat`, `fig-note`, `src`, `agenda-row`, `thanks-cols`, `backup-slide`) is defined.
    - Two problems:
      - The deck depends on another project's folder. The planned SpatialCRT repo split will break it.
      - `SpillSpatialDepSim/presentation/theme/deck.css` is a different file with the same name (`p1-` classes, still used by the archived and prelim decks). That invites someone to "fix" the path to the wrong file.
    - **Fix:** copy SUDDEN's deck.css to `presentation/standalone/theme/deck.css` (or `presentation/theme/sudden-deck.css`) and reference it locally. Note the provenance in a header comment.
    - Side finding outside scope: the SUDDEN qmd now in `sudden-meeting-2026-10-29/` references `theme/...` and `figures/...` relative to that folder, which holds neither. It will not re-render after the folder reorganization.

## NIT

- S1–S24: there are no `data-menu-title`s. SUDDEN gives every slide a short menu title, and backups get "B: ...". Add them.
- S24 Thank-you (L632) matches SUDDEN's layout (two columns, small-caps labels, Questions welcome, contact). SUDDEN's thank-you notes end with "[Backup slides follow. Press M for the menu or type a slide number and press Enter to jump.]"; add it.
- The `<i>` tags (L591, L643) render upright in the screenshots, while SUDDEN's `*...*` renders italic. Use `*BMC Medical Research Methodology*`.
- S13 card (L405): "α = 0.2, β = 1.00" formats inconsistently. Use `r f1(beta_true)` or plain "1.0".
- S6 title: "Two proposed ... trials assign" → "would assign". The second card could name the intervention: "Cross-training and joint team meetings for specialty mental health probation; counties within managed care areas".
- S12 figure: the column labels sit above the panel titles, and "Neighboring subject" crowds them. Put the panel titles on top.
- Backup S30 (L716) has a ", so" join on the slide. Change it to: "When every control is exposed, $z_i = 1 - x_i$ and the linear predictor identifies only $\alpha+\psi$ and $\beta-\psi$." Also, both-arms bias on 2×4 runs 1.4–3.1% of β (table), so "about 1–3%" is fine.
- Backup S36 title "An archived four-area map ..." reads as version history. Suggested: "Backup · Counties would be stratified within the four managed care areas".
- Backups S32 and S33 show a bare equation. Since backups may carry text, define the arguments on the slide: Y_i(own assignment, all others' assignment); **1** = all others treated.
- Backup S34 is two Greek letters and one phrase each. Cut it or merge it into S4.
- Backup notes cite question-bank codes ("Use when asked P1-Q10, P1-Q13"). The map asks each note to name the question; write the question text. The S25 note cites P1-Q10/Q13, while the map lists Q07.
- S17 notes (L508): "Across all three grids at this dependence setting" → "across all three grids and four ψ values at ρ = 0.01".
- Setup chunk: `rho_approx`, `psi_span`, `co34_dep` and `pc()` are computed but never used (L31, L88–89, L61).
- S11 notes: four sentences in a row open with "The fitted..." / "The generating...". Vary them.
- S4 Spillover card gives examples but no definition. Suggested: "Effects reach untreated neighbors (bed nets, school deworming)."

## Checks that passed

- **Map adherence (A):**
  - Order, titles and footer sections follow the map.
  - The probation trials appear in Background (S6).
  - The thank-you credits Lin, Van Deinse, NIMH K01MH129619 and BJA 15PBJA-24-GG-01896-PRJH; both match the manuscript funding statement.
  - The I.7 split (22 assignments, MSE 0.0006–0.0072; 48, MSE 0.24–0.27) is in the S14 notes and asserted in setup.
  - The time stamps sum to 24.5 min with correct running totals; see MUST-FIX 1 on script density.
- **Accuracy (B):**
  - Every on-slide number checked against the rank CSV, the summary table (S26) and Chapter 2 matches: 0.165/0.304; 0.173/0.262; 0.095/0.165; 0.008/0.262; 0.569/0.573; 2.39/0.19; 1.03/0.19; 57.1%; 40.2–60.3%; 28.9%; −0.496/−0.349; 48 of 70; counts 70/126/924 and 2/6/2; N = 50/10; 20 subjects per cluster.
  - The deck does not repeat Chapter 2's buffer-zone identifiability claim. Backup S35 states only that dropping exposed controls removes ψ variation.
- **Format (C):**
  - The title slide, Outline agenda-rows, footer, take-home box, two-column Limitations/Next steps, Thank-you layout and "Backup ·" titles with `backup-slide` all match SUDDEN.
- **Prose (E):**
  - No sentence-initial "Because", no "whereas", and no AI tools named.
  - The only ", so" join is the S30 backup line noted above.
  - Chapter line references are in HTML comments.
