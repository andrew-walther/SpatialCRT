<!-- Author: Andrew Walther. Review of the standalone build (commit 1486444), 2026-11-28. -->

## Verification notes (added after the review)

- MUST-FIX 1 confirmed in the qmd: `display_names` orders the rows Incidence-Guided Saturation, Balanced Quartiles, High Incidence Focus, Isolation Buffer, while `reach_order <- c(8L, 6L, 4L, 2L, ...)` feeds design ID 4 (Isolation Buffer) to the High Incidence Focus row and ID 2 to the Isolation Buffer row. The fix is `c(8L, 6L, 2L, 4L, 5L, 1L, 9L)`, followed by a check that each row's label matches its design ID.

# Review: Part II standalone deck (incidence_design_talk.qmd)

Deck: `SpatialCRT/projects/IncidenceDesign/presentation/standalone/incidence_design_talk.qmd` (948 lines, 23 timed slides + 21 backups).
Compared with the SUDDEN deck (`sudden-meeting-2026-10-29/sudden_talk_2026-10-29.qmd`), the 2026-11-28 map and its author decisions, OUTLINE "Standalone-first rules", Chapter 3, and the saved CSVs. I re-ran the setup chunk (lines 23–116) read-only. Every value it computes matches the chapter: 23,523 deaths; 25,594,321 person-years; annual rates 83.9, 85.9, 97.1, 100.5; college range 45.3–194.9; grid ratios 0.63/1.08 etc.; SRS MSE 0.215/0.042; guided-saturation (IGS) MSE 0.135; NC reductions 21.1–29.9%; Saturation Quadrants (SQ) 27.4%; worst-decile 0.55/0.68; power 51.8%/63.3%; N80 35–37 both arms; 28 vs 32 at β = 1.5; participation 22/9/5/1%. No figure or slide text uses τ for treatment or γ for spillover.

Slide numbers are rendered slide numbers; qmd line numbers in brackets.

---

## MUST-FIX

**M1. B12 "Treating half the colleges..." (slide 35, qmd 801–813): High Incidence Focus and Isolation Buffer rows are swapped.** `reach_order <- c(8L, 6L, 4L, 2L, 5L, 1L, 9L)` (line 101) pairs Design_ID 4 (Isolation Buffer) with the label `display_names[4]` ("High Incidence Focus") and ID 2 (HIF) with `display_names[2]` ("Isolation Buffer"). The slide shows HIF treating 15.9 colleges and reaching 27%, and Isolation Buffer treating 29.0 and reaching 22–24%. In `yearly_primary_design_means.csv`, ID 2 = HIF (29 treated, 22.2–23.5%) and ID 4 = Isolation Buffer (15.89 treated, 26.7%). Slide 16's notes (HIF 22–24%, Isolation Buffer 27%) are correct, so the backup now contradicts them.
Fix: `reach_order <- c(8L, 6L, 2L, 4L, 5L, 1L, 9L)`, leaving the row labels as they are. Add a `stopifnot()` that checks each `nc_both$Design` name against its row label.

**M2. The take-home recommends a design the audience never meets (slides 20, 21; qmd 556–610).** Slide 21's title ("Consider the two saturation designs first") and its take-home box ("both saturation designs") depend on Saturation Quadrants, and the slide 20 figure legend shows it. No main slide defines it. SQ appears only in the slide 17 and 21 notes and in backups B1–B3. SUDDEN at least said "(Saturation Quadrants is a backup variant)". Choose one fix:
- Define it once on screen. Slide 11 fig-note (line 391): "Saturation Quadrants (backup) gives the same 80/60/40/20% shares to the quadrants in random order." Slide 13 controls-only card (line 442): "Guided saturation 36.9% and Saturation Quadrants 36.7% lower paired MSE than SRS."
- Or name only Incidence-Guided Saturation in the slide 21 title and box, and keep SQ in the notes as the evidence that the gain comes from the saturation structure.

**M3. On-slide text was cut so far that the research question and the definitions the results rely on are gone (slides 4, 6, 10).** Author decision 5 asked for less text, with the detail moved into the notes. These cuts removed content the later slides need, and the detail did not go into the notes either.
- Slide 4 (qmd 197–217) is about 60% empty. The talk's question never appears in the deck: SUDDEN's "Which colleges should get it first, and how should incidence guide that choice?" and "past SUD incidence guides where the program goes while keeping the trial randomized". Add under the flow:
  - `<div class="take-home">Which colleges should receive the program first, and how should past incidence guide that choice?</div>`
  - Bullets: "Trial unit: the community college service area; the pilot runs county-wide through a college." "Outcome: an education score for trained professionals." "Colleges share what they learn, which lets training reach untreated colleges."
- Slide 6 (qmd 248–269) is about 60% empty. The gap claim is missing. Restore it in the right column: "Which clusters should be treated?" / "Options: balance incidence, vary the treated share by region, keep treated clusters apart." / "Few studies compare them under spillover and uneven incidence together." Card: "Our earlier work (BMC Medical Research Methodology, 2026) compared random and stratified allocation on small grids. This study adds uneven incidence, more designs, a 100-cluster grid and the North Carolina map."
- Slide 10 (qmd 355–385) no longer says what is estimated or how, what SRS is, or how to read a ratio, and slide 13 depends on all three. Add above the cards: "We estimate β with a spatial lag model fitted by maximum likelihood, including the true spillover term." MSE card: "Average of (β̂ − β)² over simulated trials. Lower is better." Allocation-risk card: "A trial gets one allocation. m(a) is the expected squared error at allocation a; we report the mean of the worst 10%." Line below: "SRS treats a random half of the clusters. A ratio to SRS below 1 means lower error than SRS." The coverage card's df formula (the map asked for it) can stay, but begin the card with "Share of 95% intervals that contain β:".

**M4. The both-arms guidance is missing or understated in the main talk (slides 13 and 21; qmd 443, 594–596).** The slide 13 card says only "8.3% higher paired MSE". The finding that no design was detectably better than SRS is in the notes alone. Slide 21's both-arms card gives no recommendation. Chapter 3 line 599 says: "SRS, Balanced Quartiles and Balanced Halves performed about equally ... SRS and the saturation designs are both reasonable choices." With the controls-only card next to it, the take-home slide reads as "guided saturation wins".
- Slide 13 navy card: "Guided saturation 8.3% higher paired MSE. No design was detectably better than SRS; Balanced Quartiles matched it."
- Slide 21 navy card: "No design beat SRS. Guided saturation was 8.3% higher on the grid and within 3% of SRS in NC. SRS and the saturation designs are both reasonable choices. Most designs need 35–37 colleges at β = 1."

---

## SHOULD-FIX

**Accuracy and scope**

- S1. Slides 18 and 21 (lines 528, 591): the grid worst-decile ratio 0.55 is shown without its scope. Chapter 3 line 370 says the grid tail results "come from the extreme parameter settings only and give qualified support", that grid worst-decile means are biased upward, and that their size should not be extrapolated. The NC 0.68 comes from the two refined settings (ρ = 0 and 0.5, ψ = 0.8). Slide 18 bullet: "Worst 10% of allocations relative to SRS's worst 10%: 0.55 on the grid (extreme ρ and ψ settings) and 0.68 in NC (two refined settings)." In the slide 21 card, drop the grid number or add "(extreme grid settings)".
- S2. Slide 19 bullet (line 544) never says the numbers are power: "Controls only, β = 1, 58 colleges: SRS 51.8%, guided saturation 63.3%." The figure next to it shows the controls-only panel at β = 1.5, which makes this easy to misread. Use: "Controls only, β = 1, all 58 colleges: power 51.8% with SRS and 63.3% with guided saturation; neither reaches 80%." Slide 21 line 600 also needs "at β = 1".
- S3. Slide 20 drops two qualifiers that are in the chapter (line 583) and in SUDDEN. (a) When higher-incidence colleges are more likely to volunteer, the saturation advantage is 2% or less at 20–29 colleges. Put this in the notes at least. (b) The table averages over four planning years as well as over ρ and ψ. Fig-note: "Controls only, β = 1. Table averages ρ ∈ {0, 0.5}, two spillover strengths and four years; the plot fixes ρ = 0.5 and ψ = 0.8β."
- S4. Slide 21 has no line for the other designs or the participation caveat. The map asked for two bullets; there is one. Add: "With 30 or fewer colleges, the saturation advantage is 5% or less." and "Checkerboard and 2×2 Blocking did not improve on SRS; High Incidence Focus has one fixed allocation and relies on the outcome model." Both are from chapter lines 599 and 605.
- S5. B20 (slide 43, qmd 921–931): the title claims Isolation Buffer catches up under control-only spillover, but the figure pools both regimes, and in the pooled queen panel guided saturation stays below Isolation Buffer at every β. Use the control-only panel (chapter: IGS 0.131 → 0.182, IB 0.159–0.160), or retitle to "Backup · Error changes little with effect size; under control-only spillover alone, Isolation Buffer matches guided saturation at β = 3". Drop the invented "**Exhibit.**" bullet label.
- S6. B15 (slide 38): the figure gives adjusted-test rejection of 4.4–5.4% at 15 colleges. The notes (line 854) and chapter line 581 say 4.4–5.6% (all sizes). State which range applies to which sample size in the notes.
- S7. Two on-slide numbers are typed by hand where code exists: "35–37" (line 596) and "84 → 101" (line 181, uses `range()`, which happens to equal first → last because the rates rise every year). Use `ceiling(range(na.omit(n80_both$N80_Tdf_Mean)))` and `round(annual_rates[c(1, length(annual_rates))])`.

**Visual**

- S8. Slide 9 (lines 318–343): the underbrace labels crowd each other ("spatial dependence" runs into "own treatment"), the `[` floats away from its terms, the braces sit at different depths, "+ε]." ends with a stray period, and ε is never defined. The bottom 40% of the slide is empty. Fix: shorten the labels (`\text{dependence}`, `\text{treatment}`, `\text{spillover}`, `\text{incidence}`) set with `\scriptstyle`, remove the trailing period, and add ε to the glossary ("ε: independent N(0, 1) noise"). Write the spill-forms box as "S(Z) = (1 − Z)∘WZ" and "S(Z) = WZ" so it matches ψS(Z) in the equation.
- S9. Large empty areas, about 35–60% of the slide below the content: slides 4, 5, 6, 9, 10, 12, 13, 16, 17, 21, 22. On 13, 17 and 18, use the space for the fig-notes and bullets above rather than enlarging the figures. Slide 13 fig-note: "Ratios of MSE to SRS at β = 1, queen weights. Blue lower than SRS, orange higher, grey: paired 95% interval includes 1. Coverage 0.946–0.950 for every design." This restores the colour key that was dropped. Slide 17 needs a fig-note and two bullets, as SUDDEN had: "Controls only: guided saturation 21.1–29.9% lower MSE than SRS in every year." / "Both arms: guided saturation, Balanced Quartiles and SRS within about 3%; Checkerboard and Isolation Buffer about 3–4× SRS." Slide 18 needs the reading key back: "Each bar: error across a design's allocations relative to SRS's average (thin line 5th–95th percentile, box 25th–75th, circle mean). Top grid, bottom NC."
- S10. Text too small to read: B5 (slide 28) figure text is about 9 px and unreadable. Enlarge it or show only one incidence row. Also small: slide 7 legend (about 11 px; same as SUDDEN, and the numbered map carries the slide); slide 11 quadrant labels 20/40/60/80% (about 10 px); slide 20 axis ticks (about 13 px); B1 and B7 (about 14–16 px).
- S11. Backups 25, 26, 28, 30, 31, 32, 34, 39 and 42 put their caption in full-size body text, and on 25, 32, 34 and 39 it repeats the caption already inside the image. Use `<p class="fig-note">` and remove the duplicate.

**Story**

- S12. Slide 2 notes (line 159) give the wrong order: "I'll start with the North Carolina application and the assignment methods, then ... the grid". Replace with: "I'll describe the trial setting and the spillover problem, define the designs and how we judge them, show the grid results, then apply the designs to the North Carolina map."
- S13. "Guided saturation" first appears in the slide 13 cards and the slide 17–18 titles but is never introduced as the short name. Slide 11 fig-note: "Incidence-Guided Saturation ('guided saturation') treats 80/60/40/20% of each region, with the highest share where incidence is highest."
- S14. Slide 22 limitations (lines 616–622) are terse to the point of losing their meaning. "The main fit uses the true exposure form." should say why that matters: "The main fit includes the true spillover form; omitting spillover biases every design (backup)." The fig-note "Check the backup for ..." is an instruction rather than a finding. Use SUDDEN's: "The guidance held under CAR models, a Bayesian spatial lag model and rook neighbors, except a misspecified Bayesian CAR fit (backup)."
- S15. B17 (slide 40) and B19 (slide 42) repeat each other (CAR 0.76–0.82, Bayesian lag 0.999, Bayesian CAR bias). Their numbers are also inconsistent: 0.14–0.22 and 88–90% on B17, against +0.219 and 0.877 on B19. Merge them, or keep B19 for the estimand point only. B6 (slide 29) has two bullets and nothing else; fold it into B7.

---

## NIT

- N1. On-slide ", so" join, B18 line 901: "every Isolation Buffer control is exposed, so its effect cannot be separated" → "every Isolation Buffer control is exposed, which leaves its effect unidentified".
- N2. Backup notes cite "Q-15", "Q-02" and similar IDs from the prelim question bank, which this deck does not define. Name the question ("Use if asked whether designs had equal budgets"). B13 notes say "A3 translation" (internal run label). B21 uses "keener" (use "more willing").
- N3. Slide 14 notes (line 473), "heart-failure deaths previously presumed non-sudden", is correction history. Use "The count includes heart-failure deaths, which the algorithm treats as presumed SUD."
- N4. Slide 17's figure puts the both-arms panel first; every other slide and table puts controls only first. Swap it when the figure is next regenerated.
- N5. Slides have no `data-menu-title` (SUDDEN has 43), so the menu shows the full claim titles. Add short menu titles.
- N6. B13 table: the header does not say the cells are power, and the first column is right-aligned. Use "Power with 29 colleges" / "Power with 58 colleges".
- N7. B3 (slide 26): the open-circle markers overlap the "1" tick so that they read "Θ".
- N8. Thank-you slide: identical to SUDDEN in layout. OUTLINE lists a "funding" column, but SUDDEN has none either, so leave it unless there is funding to list.
- N9. Slide 18 title uses present tense ("lowers") while slide 17 uses past ("had"). Use past tense for results throughout.

---

## A. Map adherence and timing

23 timed slides, 19.75 min. The running totals in the notes match the build report and the map (0.5 → 19.75). Slides and order follow the map. S16 (pipeline) was dropped, S18 and S19 merged into 16, S19's table moved to B12 and S23 to B13, and backups B1–B21 are present. Departures from the map: slide 21 has one bullet where the map asked for two (S4); the S16 pipeline steps that were to go into the slide 15–16 notes did not; and author decision 5 was applied so heavily on slides 4, 6 and 10 that content was lost (M3). Timing is plausible, though slide 4 at 1.0 min has too little on screen to fill a minute.

## B. Accuracy

All computed values verified (see top). Errors: M1 (swapped backup rows). Overstatement or missing scope: M4, S1, S2, S3. Inconsistencies: S6, S15. The caution that guided saturation was 8.3% worse under both-arms spillover is on slides 13 and 21, but without the matching statement that no design beat SRS and that SRS is a reasonable choice (M4).

## C. Format against SUDDEN

Title slide, Outline `agenda-rows`, footer and `data-footer-part` labels, cards, `take-home` box, two-column Limitations / Next steps, "Thank you!" layout and "Backup ·" titles with `backup-slide` all match SUDDEN. Invented or inconsistent: the "**Exhibit.**" bullet label (S5), body-text captions on backups (S11), and no `data-menu-title` (N5).

## D. Visual

No clipping or overflow on any slide. Problems are empty space (S9), small text (S10) and the equation layout (S8). The equation is a suitable size, smaller than SUDDEN's boxed equation, as the map asked.

## E. Prose

No sentence-initial "Because", no "whereas", no AI tools named, no mannered phrasing found. One ", so" join (N1), and correction history in one note (N3). Every backup note starts "Use when asked …". OUTLINE asks backup notes to say when to use the slide, so this is acceptable.

## F. Story and teaching

The deck keeps SUDDEN's sequence: setting, spillover, model, criteria, designs, grid, NC, power, participation, take-home. The cuts that worked: the long pilot boxes, the S16 pipeline, the S19 reach table and the S23 ICC slide moved to backup, and the shorter glossary. The cuts that went too far: the research question (slide 4), the design gap (slide 6), the estimator, SRS definition and ratio reading (slide 10), the both-arms conclusion (13, 21), the reading keys for figures 17 and 18, and SQ (M2). Additions that are sensible: the notation change, the t + df interval, paired-comparison wording, the tail-uncertainty caveat in the notes and limitations, and the multiplier note on slide 8. Slides 4, 6 and 10 are now too thin; no main slide is too dense.
