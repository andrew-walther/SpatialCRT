# Prelim Part II: question prep for Project 2

Author: Andrew Walther. Started 2026-11-15 from the Chapter 3 committee review (round 5), for
the oral prelim on 2026-12-07.

This file collects questions a committee member is likely to ask about Project 2 and short
answers drawn from [Chapter 3](../../paper/thesis_chapter/Thesis_Chapter.qmd), the CTJ manuscript and the code.
Slide titles below refer to the current [standalone deck](../standalone/incidence_design_talk.html). The
original questions came from the committee review
(`bios-dissertation/prelim/full-draft/notes/human-writer-review/round5/ch3/committee-proposals.md`,
items Q-01 to Q-15). This rehearsal pass checks the answers against
the current chapter and uses saved participation summaries for the adjusted power example.

## How to use this list

- **Main slide**: the talk covers the answer before questions.
- **Backup slide**: a figure or table helps answer it, but it is outside the main story.
- **Spoken answer**: a prepared sentence or two is enough.

| # | Question (short) | Where to answer in the prelim |
|---|---|---|
| Q-01 | What is β? Is it the effect a trial would report? | One outcome model links treatment, spillover, incidence and neighbors; spoken for marginal effects. |
| Q-02 | Why do saturation designs beat SRS under control-only spillover? | On the grid, the spillover regime decides which design has the lowest error; Backup · Design rules for saturation and incidence balance. |
| Q-03 | Why use incidence at all? | Backup · Guided saturation targets more incidence where regions differ. |
| Q-04 | High Incidence Focus: four times worse than SRS on the grid, slightly better in NC? | Backup · High Incidence Focus is less accurate when incidence shifts the outcome. |
| Q-05 | What if the spillover term is wrong? | Backup · Omitting spillover biases treatment estimates in identifiable grid settings; Backup · Other forms of spillover. |
| Q-06 | Why a t interval with N − p degrees of freedom? | Backup · The adjusted t interval holds coverage near 95%. |
| Q-07 | The trial team does not know the spillover regime. What should they do? | Consider the two saturation designs first when spillover reaches mainly controls. |
| Q-08 | Chapter 2 used rook neighbors. Why is queen primary here? | Backup · Under rook neighbors, Checkerboard cannot separate β and ψ. |
| Q-09 | ρ̂ is biased downward. Does that matter? | Backup · Pooled error changed little with treatment effect size; spoken for the control-only decomposition. |
| Q-10 | Why does power fall when more colleges join? | Backup · Power by number of participating colleges; spoken for the Checkerboard comparison. |
| Q-11 | NC gives about 92 deaths per 100,000, but the grid uses 35. Why? | SUD incidence is uneven across North Carolina and shifts from year to year; spoken for the grid rate. |
| Q-12 | Why not covariate-constrained randomization on incidence? | Backup · Design rules for saturation and incidence balance; spoken for constrained randomization. |
| Q-13 | Are ten incidence surfaces per configuration enough? | The grid study varied each condition a trial cannot fix in advance; spoken for precision. |
| Q-14 | Why is the Bayesian CAR model biased when the Bayesian spatial lag model is not? | Backup · Other spatial models give similar design guidance; Backup · The spatial model changes what the treatment coefficient measures. |
| Q-15 | Isolation Buffer treats 21 clusters and the others 50. Is that fair? | Backup · Design rules for targeting, spacing and SRS; Backup · Mean and worst-decile error relative to SRS. |
| Q-16 | Why saturations of 80/60/40/20% and four regions? | Backup · Design rules for saturation and incidence balance; Backup · Wider saturation spreads help under control-only spillover. |
| Q-17 | Why is ψ tied to β in the participation analysis? | Backup · Power by number of participating colleges; spoken for the rationale. |
| Q-18 | Was the interval method chosen on the same fits used to report its coverage? | Backup · The adjusted t interval holds coverage near 95%. |
| Q-19 | Does the code fit the spillover term as the text describes? | One outcome model links treatment, spillover, incidence and neighbors; spoken for the code rescaling. |
| Q-20 | Does the recommendation hold if only 20 to 30 colleges join? | If fewer colleges join, the saturation advantage shrinks. |
| Q-21 | What do the worst-decile ratios tell us? | Under controls-only spillover, guided saturation reduced worst-decile error; Backup · Mean and worst-decile error relative to SRS. |

## Questions and suggested answers

### Q-01. What exactly is β? Is it the effect a trial would report?

β is the structural coefficient on a cluster’s own treatment, in residual standard
deviations, before the spatial multiplier (I − ρW)⁻¹ propagates the change. For a specified
assignment change, the fitted model first computes changes in own treatment and spillover
exposure, then applies that multiplier to both. The chapter compares designs on estimation of
β under the spatial lag model. A trial could define a marginal contrast for its policy
question and derive it with the fitted model. The design comparison does not establish its
accuracy for that contrast.

*Sources:* Chapter 3, Spatial Weights and Outcome Model and Estimation and Performance Criteria.

### Q-02. Why do the saturation designs beat SRS when spillover reaches only controls?

To estimate β, the model has to separate a cluster’s own treatment from its spillover
exposure. Under control-only spillover, exposure is (1 − Z)∘WZ. Variation in the treated
neighbor share among controls helps separate ψ from β. The saturation designs give
controls a range of neighbor exposures by varying the treated share across regions.
Checkerboard and 2×2 Blocking give controls more similar exposure. Saturation Quadrants
and Incidence-Guided Saturation had similar accuracy, which points to the shared
saturation structure as the main source of the gain.

*Sources:* Chapter 3, Design Performance by Spillover Regime, Appendices A2 and A6,
and Backup · Design rules for saturation and incidence balance and Backup · Under rook neighbors, Checkerboard cannot separate β and ψ.

### Q-03. Then why use incidence at all?

The two saturation designs had similar pooled MSE under queen contiguity at β = 1.
Saturation Quadrants had MSE 0.090 and Incidence-Guided Saturation had 0.091 (Nemenyi p = 0.99).
The comparison did not establish equivalence. Incidence guidance places higher treatment
shares in higher-incidence regions. Relative to Saturation Quadrants, the share of summed
local incidence rates assigned to treatment rose by 2.1 to 3.1 percentage points on the grid
and 0.7 points on the North Carolina map, where the regions had similar mean incidence.
With unequal populations, a share of summed rates differs from a share of deaths.

*Sources:* Chapter 3, Design Guidance by Spillover Regime, Appendix A6, and Backup · Guided saturation targets more incidence where regions differ.

### Q-04. High Incidence Focus is four times worse than SRS on the grid but slightly better in NC. Which do we believe?

The fourfold and slightly lower ratios describe the both-arms allocation-risk comparisons:
3.81 times SRS on the grid and 0.93 in North Carolina. Grid outcomes depend on incidence
(τ = 1), and the estimator includes it. Treating the top half by incidence leaves little
treatment variation after adjustment. In the primary North Carolina model, τ = 0 and
incidence is omitted from the fit. When incidence shifted the outcome and entered the fit in
a hypothetical sensitivity analysis, High Incidence Focus MSE rose 3.68 to 4.44 times its
primary North Carolina value under both-arms spillover. The North Carolina comparison used
one possible High Incidence Focus assignment, and its inference rests on the outcome model.

*Sources:* Chapter 3, design guidance and North Carolina sensitivity analyses, and Backup · High Incidence Focus is less accurate when incidence shifts the outcome.

### Q-05. The primary estimator is an oracle. What happens when the analyst gets the spillover term wrong?

The non-oracle fit omitted the exposure covariate and retained incidence on the grid.
At β = 1, bias ranged from −0.400 to −0.121 and coverage from 0.536 to 0.907 across
designs and neighbor types, excluding rook Checkerboard, whose treatment coefficient
is aliased. Incidence-Guided Saturation still had the smallest pooled MSE among the
six detailed designs under both neighbor types.

The North Carolina sensitivity analyses compare proportional, binary and count
exposure, using the same form to generate and fit outcomes in each run. With binary
exposure, the lower MSE ratios for saturation concern only the identifiable fits
for each design. Fitting a different form or neighbor definition from the generator
remains an open question.

*Sources:* Chapter 3, Limitations and Appendices A11 and A14, and Backup · Omitting spillover biases treatment estimates in identifiable grid settings.

### Q-06. Why a t interval with N − p degrees of freedom? Where does it come from?

With 58 colleges in the main case study, the 95% Wald interval covered 92.6% to 93.6%
across designs and regimes. We multiplied the model standard error by √(N/(N − p))
and used a t quantile with N − p degrees of freedom. Here p counts the fitted
regression coefficients, including the intercept, plus ρ. The factor changes the
residual variance divisor from N to N − p. This is analogous to the correction in
linear regression and the HC1 estimator (MacKinnon and White 1985). Its use in the
spatial lag model is approximate.

Together the two corrections gave coverage from 94.1% to 94.9% in the main
case study and were the only combination of the two corrections that met the
94% to 96% rule there. The independent participation simulations checked the
choice afterward (Q-18). A separate comparison of bootstrap and profile-likelihood
intervals used a different set of fits (Appendix A14).

*Sources:* Chapter 3, Estimation and Performance Criteria and Appendix A14, and Backup · The adjusted t interval holds coverage near 95%.

### Q-07. A trial team usually doesn't know the spillover regime. What should they do?

Ask which spillover regime is plausible and how many colleges are likely to join.
On the queen grid at β = 1, guided saturation MSE was 36.9% lower than SRS under
control-only spillover (95% interval 34.5% to 39.2% lower) and 8.3% higher under
both-arms spillover (5.6% to 11.0% higher). These percentages both use SRS as the
denominator. The two saturation designs were within 3% of SRS in North Carolina
under both-arms spillover. When spillover mainly reaches controls and most colleges
join, consider guided and random-order saturation first. When it reaches both arms,
SRS and the saturation designs are reasonable choices. Under control-only spillover,
the saturation designs’ advantage over SRS shrinks as participation falls (Q-20).

*Sources:* Chapter 3, Sampling Designs Compared to Simple Random Sampling and Design Guidance
by Spillover Regime, and Consider the two saturation designs first when spillover reaches mainly controls.

### Q-08. Chapter 2 used rook neighbors. Why is queen primary here?

Under rook contiguity on the rectangular grid, Checkerboard gives WZ = 1 − Z exactly. The spillover covariate equals 1 − Z in both regimes, and the coefficient on Z estimates
β − ψ. Queen contiguity gives a separate treatment coefficient for Checkerboard, which
lets us compare all six designs on the same estimand. Corner contacts are also plausible
exposure routes between service areas. Rook results are reported in full as a
sensitivity analysis. The same two designs led among the six detailed designs when pooled over
both regimes at β = 1 (Appendix A10).

### Q-09. ρ̂ was biased downward. Does that affect the conclusions?

Under queen contiguity and control-only spillover, the estimation error in ρ̂ enters
β̂ through a term β(ρ − ρ̂)g (Appendix A3). Its variance increases with β for
Incidence-Guided Saturation in the reported runs. At ρ = 0, g is related to the
fraction of treated neighbors among treated clusters and is zero for Isolation Buffer.
In the queen control-only decomposition, variance of this term rose from 0.008
to 0.061 for guided saturation as β rose from 0.8 to 3. It stayed below 0.0002 for
Isolation Buffer. This helps explain why Isolation Buffer had lower control-only MSE
on the queen grid at β = 3. On the rook grid guided saturation retained lower MSE.
The estimated MSE rise for guided saturation was mainly variance. Squared bias was
at most 3% of its MSE.

*Sources:* Chapter 3, sensitivity results and Appendix A3, and Backup · Pooled error changed little with treatment effect size. Its two
panels pool regimes. Use the control-only comparison in the notes for this question.

### Q-10. Why does power fall when more colleges join, for example Checkerboard under control-only spillover?

In the participation simulations, non-participating colleges count as untreated and
neither transmit nor receive spillover. With an interspersed design and high
participation, controls tend to have similar exposure. That leaves less variation
to separate treatment from spillover. The simulations sample participant sets
separately at each size, and power estimates can fall between adjacent points.

For Checkerboard at β = 1.5, ρ = 0.5 and ψ = 0.8β under control-only spillover,
adjusted-test power averaged 64.7% with 29 colleges and 33.9% with 58 over the four
planning years. This example uses random volunteering and τ = 0. It illustrates
why more participating colleges need not improve power for every allocation rule.

*Sources:* Chapter 3, participation analysis and Appendix A14, and Backup · Power by number of participating colleges.
Exact values 0.646875 and 0.339 use the four-year mean of Power_Tdf in
[the saved participation settings](../../application/results/methods_ext_2026-10/summaries_v2/a3_settings.csv).

### Q-11. The North Carolina data give about 92 deaths per 100,000. Why does the grid use 35?

23,523 / 25,594,321 × 100,000 = 91.9 per 100,000 person-years at ages 18 to 64, with the
corrected numerator that includes heart-failure deaths. The grid base rate of 35 comes from
published US rates (Mirzaei et al.) and was not meant to match NC. In the Poisson mechanism
the rates are rank-scaled, and the base rate matters through the ranks and ties. The case
study uses the observed NC rates directly. The sources differ in case definition, age range and period. The chapter does not
quantify how much each difference contributes to the rate gap.

*Sources:* Chapter 3, Incidence Generation and Purpose, Observed Inputs and Simulated Outcomes.

### Q-12. Why not compare against covariate-constrained randomization on incidence?

We compared balance by stratification rather than searching all balanced allocations.
Balanced Quartiles and Balanced Halves stratify on incidence rank and showed no
detectable difference from SRS in mean MSE within either regime. This is a comparison
of these designs, not a test of all covariate-constrained schemes. Balancing incidence
alone leaves a range of exposure patterns possible. An allocation rule that constrains
both incidence and exposure is a possible extension.

*Sources:* Chapter 3, Introduction, Sampling Designs Compared to Simple Random Sampling,
and Appendix A6, and Backup · Design rules for saturation and incidence balance.

### Q-13. Why ten incidence surfaces per configuration? Is that enough?

The incidence surface is the primary sampling unit. There are ten independent
surfaces per configuration and 50 across the five configurations. We compute
Monte Carlo standard errors from the surface-level metrics and pair designs on
the same surfaces. The supplementary paired comparisons use the 50 independent
configuration-by-surface units and address the dependence among blocks that reuse
a surface. The more descriptive block-level Friedman comparisons do not account
for that dependence.

For queen contiguity at β = 1, all statistically distinguishable adjacent
pairs in the pooled MSE ordering favored the better design in at least 48 of
50 units. SRS and Balanced Quartiles were the exception to the separation:
SRS had lower MSE in 29 of 50 units and the paired p-value was 0.15. Those
checks support the stronger comparisons and leave the close ones uncertain.

*Sources:* Chapter 3, Simulation Design and Appendix A8, and Backup · Eight-design paired comparisons with SRS.

### Q-14. Why is the Bayesian CAR model biased when the Bayesian spatial lag model isn't?

The data come from the spatial lag model, whose mean is (I − ρW)⁻¹(α + βZ + ψS + …). A CAR
model puts the spatial structure in the errors and fits the mean α + βZ + ψS(Z). On
spatial lag data its treatment coefficient generally targets a different quantity when
ρ > 0 (Wall 2004). The maximum likelihood CAR fit
to the same data shows the same bias: 0.110 under both-arms and 0.205 under control-only
spillover at ρ = 0.5, and at most 0.005 when the CAR model is fit to CAR data. The comparison measures the difference between the two models’ treatment coefficients.

*Sources:* Chapter 3, Spatial Model and Bayesian Fits and Appendix A14.

### Q-15. Isolation Buffer treats 21 clusters and the others treat 50. Is the comparison fair?

It compares the designs as specified, not at equal cost (Limitations). Isolation Buffer's
treated count is set by the graph: under queen contiguity on a 10 × 10 grid, no more than 25
clusters can be treated without two treated clusters touching. Under proportional exposure, its exposure vector is the same under both regimes since
WZ = 0 at every treated cluster. In the both-arms queen grid allocation-risk study its
mean MSE was 3.80 times SRS. The study does not isolate how much of that gap comes from
the smaller number treated.

*Sources:* Chapter 3, Allocation-Specific Risk in North Carolina, Limitations and Appendix A2.

### Q-16. Why saturations of 80/60/40/20% and four regions?

We tried four equal quadrants with treatment shares of 20%, 40%, 60%, and 80% as an initial
design idea. In the guided version, the highest-incidence quadrant gets the largest treated
share. That setup performed well under control-only spillover in the main simulations. We then
varied the number of equal-size regions and the spread of the treatment shares on the grid to
see how the alternatives performed.

Under control-only spillover, widening the highest and lowest shares from 60/40 to 90/10
lowered mean squared error (MSE) for every region count we tested. At 90/10, the guided
quadrants had 0.59 times the MSE of simple random sampling (SRS), compared with 0.67 for the
original design. Under both-arms spillover, the guided quadrants' MSE rose from 1.00 to
1.22 times SRS over the same change. The preferred spread depends on which spillover regime
the trial expects. The sensitivity analysis used equal-size partitions of the simulation grid.

*Slide note:* Backup · Design rules for saturation and incidence balance shows the initial design. Backup · Wider saturation spreads help under control-only spillover shows alternatives, with ratios pooled across the five treatment effect sizes.
See Chapter 3, lines 955–983.

### Q-17. Why is ψ tied to β in the participation analysis?

The participation analysis sets ψ = κβ with κ ∈ {0.5, 0.8}, while the main study fixes ψ
separately. Tying them means an intervention with no effect also has no spillover, which the
size calculation at β = 0 needs, and it keeps the ratio of spillover to direct effect the same
along each power curve.

*Sources:* Chapter 3, Partial Participation and Sample Size and Appendix A5.

### Q-18. Was the interval method chosen on the same fits used to report its coverage?

Yes for the main case-study fits, and the chapter says so. The participation runs are new
simulations that played no part in the choice. In them the interval had size 4.4% to 5.6% and
coverage from 94.0% to 95.6% at β = 1 across the participant counts and settings reported
in the calibration table. That is the independent check (Appendix A14 and Backup · The adjusted t interval holds coverage near 95%).

### Q-19. Does the code fit the spillover term as the text describes?

The grid code passes ψS(Z) as the exposure column and estimates its coefficient.
At the generating value, that coefficient is 1. Multiplying a column by a nonzero
constant leaves its span unchanged and only rescales that column’s coefficient.
The treatment coefficient and its standard error are unchanged. Aliasing is also
unchanged. The participation code passes the unscaled exposure. The paper writes
the treatment coefficient as β and the incidence coefficient as τ, while these
R scripts use tau for treatment, beta or beta_inc for incidence, and gamma for spillover.

On the grid, both the oracle and non-oracle fits estimate τ on the 0-to-1
incidence scale. A one-unit incidence contrast contributes τ residual standard
deviations to the linear predictor before spatial propagation, holding treatment
and exposure fixed. Changing τ shifted each design’s mean MSE for β by at most
3.4% relative to τ = 1 in the reported sweep.

*Sources:* [grid code](../../code/05_run_simulation.R#L294),
[participation code](../../application/code/methods_ext_participation.R#L23),
Chapter 3, Appendix A12, and Backup · Every grid fit estimates τ.

### Q-20. Does the recommendation hold if only 20 to 30 colleges join?

Under control-only spillover and random volunteering, mean MSE for the saturation designs
was 4% to 5% below SRS with 29 colleges and about 1% below SRS with 20. When higher-incidence
colleges were more likely to volunteer, the reduction was 2% or less at both counts. The small
accuracy gain leaves room to weigh incidence targeting and logistics.

*Sources:* Chapter 3, Power Analysis for Partial Participation and Appendix A14.

### Q-21. What do the worst-decile ratios tell us?

Under control-only spillover, the mean conditional MSE among the worst tenth of
sampled guided-saturation allocations was 0.55 times the SRS worst-decile mean on
the grid and 0.68 in North Carolina. The grid result averages only the extreme
combinations of spatial dependence and spillover strength. The North Carolina
result averages two refined settings, with ρ = 0 or 0.5 and ψ = 0.8. Grid tail
membership is uncertain because each assignment has finitely many simulated outcomes.
These comparisons describe sampled allocations under the study model.

*Sources:* Chapter 3, Allocation-Specific Risk on the Grid and Allocation-Specific
Risk in North Carolina, Table 3; Under controls-only spillover, guided saturation
reduced worst-decile error.

## Topics to think about beyond the written chapter

- How the estimand β relates to what the trial will report (Q-01).
- What the trial team expects about participation and spillover, which decides which result
  applies (Q-07, Q-20). Ask Dr. Simpson before the prelim if possible.
- The limits of the oracle assumption and what a misspecified exposure would do (Q-05).
- Where the project goes next: other saturation sets, other exposure forms, and estimands
  other than β (Q-01, Q-05, Q-16).
