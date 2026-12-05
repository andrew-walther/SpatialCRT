---
pagetitle: "Sampling Design for Spatial Cluster Randomized Trials Under Heterogeneous Incidence"
author: Andrew Walther
format:
  revealjs:
    theme: [simple, ../theme/unc-gillings.css, ../theme/prelim-overrides.css, ../theme/deck.css, ../standalone/theme/standalone.css]
    slide-number: true
    menu:
      numbers: true
    width: 1920
    height: 1080
    margin: 0.04
    center: false
    transition: fade
    incremental: false
    auto-stretch: false
    embed-resources: true
    html-math-method: mathjax
    footer: "Andrew J Walther &middot; December 2026"
    include-after-body: ../theme/footer-part.html
---



## {.section-divider data-background-color="#13294B" data-menu-title="Part II" data-footer-part="Part II"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Part II</span>
Spatial CRT - Incidence
<span class="divider-sub">Sampling designs when incidence varies across space</span>
</div>
:::

::: {.notes}
[0.25 min | running 0.25]

- Part I used small regular grids to consider whether the allocation rule matters when spillover and spatial dependence are present. Now, Part II applies the same framework to a real trial design problem where the geography also differs in the historical incidence rate of sudden deaths.
:::

## Sudden unexpected death has a large and uneven toll on working age adults {data-menu-title="SUD incidence" data-footer-part="Part II - Background"}

::: {.columns}
::: {.column width="50%"}
<h3>Nationally</h3>

- **Sudden unexpected death (SUD):** an unexpected natural death outside the hospital in a working-age adult
- About **49 per 100,000 men and 22 per 100,000 women** aged 20–64 each year (US estimate, Mirzaei et al., from SUDDEN adjudication in Wake County)
- About **2 million years of life lost**, **10%** of all-cause years of life lost at these ages, and about $51 billion in lifetime productivity loss

<p class="src">Mirzaei et al., Medical Care 2019; Gan et al., J Gen Intern Med 2019.</p>
:::
::: {.column width="50%"}
<h3>North Carolina (2018–2021)</h3>

<div class="cards">
<div class="card"><span class="big-stat">23,523</span><br/>presumed SUD deaths among adults aged 18–64, from NC death certificates</div>
<div class="card"><span class="big-stat">84 → 101</span><br/>statewide deaths per 100,000 per year, 2018 → 2021</div>
<div class="card amber"><strong>SUD is higher in rural counties.</strong> In 2014 the mean county incidence was about 100 per 100,000 in highly rural NC counties versus 68 in highly urban counties (Gan et al.)</div>
</div>
:::
:::

::: {.notes}
[1 min | running 1.25]

- Sudden unexpected death, or SUD, is an unexpected natural death outside the hospital in a working-age adult. Published estimates are about 49 per 100,000 men and 22 per 100,000 women aged 20 to 64 each year. These deaths account for about two million years of life lost, roughly 10 percent of all years of life lost at these ages.

- North Carolina death certificates, for adults aged 18 to 64, give 23,523 presumed SUD deaths from 2018 to 2021. The statewide rate rose each year, from 84 to 101 per 100,000.

- SUD also varies by place. In 2014 the mean county incidence was about 100 per 100,000 in highly rural counties and 68 in highly urban counties.

- That variation across places is what makes the design question in this part different from Part I.

-----

- **Question: Why are North Carolina's rates (84 to 101) higher than the national estimates?** The national figures average about 35 per 100,000 across the sexes. The two come from different sources, age ranges (20 to 64 versus 18 to 64), periods and case definitions. The North Carolina count applies the Gan et al. case-identification algorithm to death certificates and uses a corrected count that includes heart-failure deaths, which means the rates are not directly comparable.

- **Question: Where do the national estimates come from?** Mirzaei et al. adjudicated every out-of-hospital death among people aged 20 to 64 in Wake County from 2013 to 2015 and extrapolated the Wake County incidence to the United States by age and sex.

:::

## A pilot study for SUD prevention in Lenoir County is a starting point for a statewide trial {data-menu-title="Trial question" data-footer-part="Part II - Background"}

<div class="flow-h flow-big">
<div class="step"><b class="k">Problem</b>Sudden death rates vary by place and can be influenced by access to care, income, and rurality.</div><div class="arrow">→</div>
<div class="step"><b class="k">Pilot study</b>Teach prevention to healthcare professionals through a conference at Lenoir Community College.</div><div class="arrow">→</div>
<div class="step amber"><b class="k">Statewide trial</b>Expand SUD prevention training to other colleges in NC.</div><div class="arrow">→</div>
<div class="step navy"><b class="k">Assignment</b>Choose which colleges receive the program.</div>
</div>

<div class="take-home">Which colleges should receive the prevention program, and how should past SUD incidence guide treatment assignment?</div>

- The trial assigns college service areas and measures an education score for trained professionals.
- Professionals can share what they learn with untreated colleges.
- Early effects are expected in process measures (taking medicine, timely clinic visits, etc.), not SUD rates. A trainee education score is the planned outcome.

::: {.notes}
[1.25 min | running 2.5]

- Sudden death rates differ by place and can be influenced by access to care, income and rurality. A pilot study would teach prevention to healthcare professionals through a conference at Lenoir Community College, and the plan is to expand the training to other community colleges in North Carolina.

- That leaves an assignment question, which is the research question for this part: which colleges should receive the program, and how should past SUD incidence guide that choice? In this part, the colleges are the clusters, and "college" and "cluster" mean the same thing.

- The trial would assign whole college service areas and measure an education score for the professionals trained. Professionals can share what they learn with colleges that were not treated, which means spillover is possible, as in Part I.

- Early effects are expected in process measures, such as taking medicine and timely clinic visits, and not in SUD rates, which is why the planned outcome is the trainee education score.

-----

- **Question: What does the pilot involve?** It would teach prevention through workforce development and disaster response in Lenoir, Greene and Jones counties.

:::

## Part II extends the Part I design comparison to heterogeneous incidence {data-menu-title="Prior work and extensions" data-footer-part="Part II - Background"}

::: {.bridge style="font-size: 0.95em;"}
::: {.card}
<h3>Prior work</h3>

- Compared simple random sampling with block stratified sampling
- Small regular grids: 2×4, 3×3 and 3×4
- Spatial lag model with spillover ($\psi$) and spatial dependence ($\rho$)
- Binary spillover exposure and rook neighbors
- Judged by average error and the worst allocations
:::
<div class="arrow">&rarr;</div>
::: {.card .navy}
<h3>Extensions to the method</h3>

- Heterogeneous outcome incidence, with an incidence term ($\tau$) in the model
- Six candidate designs that use incidence, geography, or both
- A 100-cluster grid, then a case study of 58 North Carolina community college service areas
- Interval coverage and worst-decile error as added criteria
- Proportional spillover exposure and queen neighbors
:::
:::

::: {.notes}
[1 min | running 3.5]

- In Part I we compared simple random sampling with block stratified sampling on small regular grids: 2×4, 3×3 and 3×4. The model was a spatial lag model with spillover and spatial dependence, and we judged the rules by average error and by the worst allocations.

- This part keeps that framework and changes the model. Outcome incidence now varies across places, which means the model gains an incidence term. Spillover exposure is now proportional to the share of a cluster's neighbors that are treated, where in Part I it was binary.

- Neighbors now include shared corners (queen contiguity) as well as shared edges, and rook neighbors become a sensitivity analysis. We also compare six candidate designs that use incidence, geography or both.

- The evaluation is broader. We move from small grids to a 100-cluster grid and to the 58 North Carolina community college service areas, and we add interval coverage and the worst-decile error to the criteria.

-----

- **Question: Why six candidate designs on this slide when the backups compare eight?** Saturation Quadrants gave nearly the same results as Incidence-Guided Saturation, and Balanced Halves gave nearly the same results as Balanced Quartiles, so the main deck shows one of each pair. The backup slides report all eight (design variants backup).
:::

## The 58 North Carolina community college service areas compose the case study clusters {data-menu-title="College service areas" data-footer-part="Part II - Background"}

::: {.columns}
::: {.column width="71%"}
<img src="../figures/cc_service_areas_deck.png" class="fig-full" style="max-height: 860px; margin-top: -0.3em;" alt="North Carolina counties colored and numbered by the community college whose service area they belong to, with a legend naming all 58 colleges">
:::
::: {.column .smallcol width="29%"}
<div class="flow-h" style="flex-direction: column; gap: 0.3em; margin-top: 0;">
<div class="step"><b class="k">100 counties</b>Each assigned to its primary serving college (state list of colleges and the counties they serve)</div>
<div class="step"><b class="k">58 service areas</b>31 colleges serve one county, 18 serve two, 9 serve three to seven</div>
<div class="step"><b class="k">Shared counties</b>Bertie and Northampton (hatched) also lie in Roanoke-Chowan's network; each is assigned to its primary college</div>
<div class="step navy"><b class="k">Neighbors</b>Two service areas are neighbors if they share a border or a corner (legal boundaries, including across water)</div>
</div>
<div class="card amber" style="margin-top: 0.5em; font-size: 0.8em; padding: 0.4em 0.7em;">
<ul style="margin: 0; padding-left: 1.1em;">
<li>Education score is the measured outcome</li>
<li>Historical SUD incidence guides cluster assignments</li>
</ul>
</div>
:::
:::

::: {.notes}
[1.25 min | running 4.75]

- North Carolina has 100 counties, and the community college system serves them through 58 schools. We assigned each county to its primary serving college, and the resulting 58 service areas are the clusters for the case study. Thirty-one schools serve one county, 18 serve two, and 9 serve between three and seven counties.

- Bertie and Northampton counties, which have a hatched pattern on the map, also lie in Roanoke-Chowan's network, and each is assigned to its primary college. These assignments are for the analysis only and do not limit which counties a college serves in practice.

- Two service areas are neighbors if they share a border or a corner, using the legal boundaries, including across water. These are queen neighbors, which differ from the rook neighbors used in Part I.

- The outcome for each college or cluster is the mean education score of the professionals assessed at each college, and historical SUD incidence plays a role in guiding which colleges are treated in the case study.

-----

- **Question: Do these service areas match the real catchments of each college?** No. We made the county-to-college assignments for the analysis only, and they do not limit which counties a college serves in practice. Every county is assigned to a single primary college so that the clusters partition the state.
:::

## The spatial autoregressive model generates outcomes and estimates the treatment effect {data-menu-title="Outcome model" data-footer-part="Part II - Methods"}

<div style="margin-top:0.1em;text-align:center;font-size:0.90em">

$$
\mathbf{Y}=\underbrace{(\mathbf{I}-\rho\mathbf{W})^{-1}}_{\scriptstyle\text{spatial dependence}}
\Bigl[\underbrace{\beta\mathbf{Z}}_{\scriptstyle\text{treatment}}+
\underbrace{\psi\mathbf{S}(\mathbf{Z})}_{\scriptstyle\text{spillover}}+
\underbrace{\tau\mathbf{X}}_{\scriptstyle\text{incidence}}+
\boldsymbol{\varepsilon}\Bigr]
$$

</div>

<div class="spill-forms"><span class="grp"><span class="lab">Control only:</span> $\mathbf S(\mathbf Z)=(\mathbf 1-\mathbf Z)\circ(\mathbf W\mathbf Z)$</span><span class="grp"><span class="lab">Both arms:</span> $\mathbf S(\mathbf Z)=\mathbf W\mathbf Z$</span></div>

<div class="glossary">
<span class="sym">$\mathbf Y$</span><span>outcome vector</span><span class="sym">$\rho$</span><span>spatial dependence parameter</span>
<span class="sym">$\mathbf W$</span><span>neighbor weight matrix (row-standardized queen weights)</span><span class="sym">$\beta$</span><span>treatment effect coefficient</span>
<span class="sym">$\mathbf Z$</span><span>treatment vector</span><span class="sym">$\psi$</span><span>spillover effect coefficient</span>
<span class="sym">$\mathbf X$</span><span>scaled incidence rates</span><span class="sym">$\tau$</span><span>incidence effect coefficient</span>
<span class="sym">$\boldsymbol{\varepsilon}$</span><span>independent noise, $\varepsilon_i \sim \mathrm N(0,1)$</span><span></span><span></span>
</div>

<p class="src" style="text-align:center; margin-top:0.6em;">Notation change from Part I: treatment $x$ is now $\mathbf Z$, spillover exposure $z$ is now $\mathbf S(\mathbf Z)$, and $\mathbf X$ is incidence</p>

<div class="callout-center" style="margin-top:0.6em;">$\beta$ is the quantity of interest; $\psi$ and $\rho$ account for spillover and spatial dependence</div>

::: {.notes}
[1.5 min | running 6.25]

- We use a similar spatial lag model as in Part I, which is written in matrix form with some updated notation. Z is the treatment vector and S(Z) is the spillover exposure function. X is a new quantity which holds scaled incidence rates, and tau is its corresponding coefficient. Beta, psi, and rho all keep their prior definitions. Under control only, only untreated clusters receive spillover, and under both arms every cluster does. Both use W times Z, which is the share of a cluster's neighbors that are treated.

- Beta is the effect of a cluster's treatment before the outcomes spread between neighbors and it is the quantity of interest in the model. Psi scales exposure to treated neighbors, and rho is the spatial dependence parameter.

- We define rho with row-standardized weights and consider values from 0 as independence up to 0.5 which represents strong dependence.

- Tau is the change in a cluster's outcome from the lowest to the highest incidence, before the outcomes spread between neighbors. In the grid simulations, tau is specified as one, and we also varied it from 0 to 2 in sensitivity analyses. In the case study, we assume incidence is not associated with the education outcome, and therefore tau is zero, such that incidence only guides treatment assignments.

-----

- **Question: Why are effects in residual standard deviations?** The noise ε has standard deviation 1, which means β is measured in units of the noise standard deviation. Measured before spatial spread, τ = 1 raises the outcome by one noise standard deviation from the lowest to the highest incidence, which equals the primary effect β = 1.

- **Question: What are the control-only and both-arms forms of S(Z)?** With row-standardized weights, WZ is the share of a cluster's neighbors that are treated. Under both arms, S(Z) = WZ for every cluster. Under control only, S(Z) = (1 − Z) ∘ WZ, which means only untreated clusters receive spillover.

- **Question: Why is τ zero in the North Carolina analysis?** The investigator specifies τ according to whether incidence is expected to shift the outcome, and observed incidence guides the assignments here without shifting the education score. A matched hypothetical sensitivity analysis lets incidence shift the simulated outcome (τ = 1) and adds incidence to the fitted model.

- **Question: Is Part I's ρ = 0.01 really weak dependence?** Part I's generating weights were not row-standardized, which means 0.01 corresponds to about 0.4 to 0.6 on the row-standardized scale used for fitting. A matched-weight rerun is planned after the prelim.

- **Question: Where is the intercept?** The generating model has none, and the fitted model includes one.
:::

## Candidate designs are judged by their average error, coverage intervals, and downside risk {data-menu-title="Design criteria" data-footer-part="Part II - Methods"}

<div class="callout-center" style="margin-top:0.2em;">We estimate $\beta$ by maximum likelihood in a spatial autoregressive (SAR) lag model with a spillover term</div>

::: {.cards .three .crit-cards}
::: {.card}
<h3>Mean squared error</h3>

$$\mathrm{MSE}=E\left[(\hat\beta-\beta)^2\right]$$

Average squared error across simulated trials. Lower is better.
:::
::: {.card .navy}
<h3>Coverage</h3>

Share of 95% intervals containing $\beta$. Intervals use the $t$-distribution for nominal coverage, with a standard error correction <span class="cite">(MacKinnon and White, 1985; Leyrat et al., 2018)</span>

$$\hat\beta \pm t_{0.975,\,N-p}\,\widehat{\mathrm{SE}}\sqrt{\tfrac{N}{N-p}}$$
:::
::: {.card}
<h3>Allocation risk</h3>

Each trial gets a single assignment out of many possible allocations. We average the largest 10% of the assignment-specific expected squared errors $m(a)$.

$$m(a)=E_{\boldsymbol{\varepsilon}}\left[(\hat\beta-\beta)^2\mid a,\mathbf{X}\right]$$
:::
:::

<div class="take-home">Simple random sampling (SRS) treats a random half of the clusters. A ratio to SRS below 1 means lower error.</div>

::: {.notes}
[1 min | running 7.25]

- We estimate beta by maximum likelihood in the spatial autoregressive lag model, and we judge each design on three criteria.

- The first is mean squared error, or MSE, which is the average squared difference between the estimate and the true beta across simulated trials. Lower is better.

- Next is coverage, the share of 95 percent intervals containing the true parameter value. We used t-based intervals with a standard error correction to meet the nominal coverage level.

- We also consider the allocation risk. In practice, a trial draws only one assignment. We therefore consider how large the estimation error can be for a particular allocation. For each assignment, we calculate the expected squared error and average the worst 10 percent of those across all sampled assignments.

- In evaluation, we use simple random sampling, or SRS, as the benchmark and report error ratios relative to SRS for the candidate designs.

-----

- **Question: Why a t interval instead of the Wald interval?** In the North Carolina simulations the Wald intervals covered only 0.926 to 0.936, and the corrected t intervals covered 0.941 to 0.949. On the grid, the t intervals covered 0.946 to 0.950 across designs. The correction multiplies the standard error by the square root of N over N minus p, where N is the number of clusters and p is the number of fitted coefficients.

- **Question: How many assignments and outcomes were simulated?** On the grid, 250 fits per scenario (25 assignments for each of 10 incidence surfaces). In North Carolina, 100 sampled assignments, with the randomized designs later rerun with 400 outcomes each.

- **Question: How reliable is the worst-decile estimate?** With 100 sampled assignments, each worst decile contains ten draws, and its membership was flagged as uncertain in all 112 refinement settings for designs with more than one possible assignment.
:::

## Candidate designs and random sampling assign treated clusters differently {data-menu-title="Assignment designs" data-footer-part="Part II - Methods"}

<img src="../figures/prelim2_main_design_assignments.png" alt="Example grid assignments grouped as targeting, balance, separation, and simple random sampling" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:700px!important;object-fit:contain">

<div class="callout-center">Incidence-guided saturation assigns treatment shares of 80%, 60%, 40% and 20% from highest to lowest regional incidence. Saturation Quadrants uses the same shares in random order.</div>

::: {.notes}
[1 min | running 8.25]

- The figure shows one example assignment from each design on a 10×10 grid, grouped by how the design chooses clusters, with simple random sampling as the reference.

- The incidence-guided designs use the incidence rates. Incidence-guided saturation divides a grid into four regions, ranks them by mean incidence, and treats 80, 60, 40 and 20 percent of the clusters from the highest-incidence region to the lowest. High Incidence Focus treats the clusters above the median incidence rate.

- The balance designs distribute treatment evenly. The Balanced Quartiles design divides the clusters into four incidence strata and treats half of each, and the 2×2 Blocking design randomly treats half of the clusters in each 2×2 block.

- The separation designs attempt to isolate treated clusters from each other. The Isolation Buffer design treats a random cluster and surrounds it with controls while the Checkerboard design alternates treated and control clusters.

-----

- **Question: What is Saturation Quadrants?** A variant of guided saturation with the same 80, 60, 40 and 20 percent shares assigned to the quadrants in random order instead of by incidence. The Design variants backup describes it.

- **Question: Why does Checkerboard need special handling?** Under rook neighbors, WZ = 1 − Z on the grid, which means treatment and spillover cannot be separated and the fitted treatment coefficient estimates β − ψ. Under queen neighbors, β is identifiable but control-only spillover is only weakly separated from treatment. We keep Checkerboard in the comparison and flag aliased estimates.

- **Question: Why does Isolation Buffer treat fewer clusters?** It chooses clusters one at a time at random from those that are neither treated nor adjacent to a treated cluster, until none remain. That treats about 38 clusters under rook neighbors and 21 under queen.

- **Question: Do all the designs treat the same number of clusters?** On the grid, every design treats 50 of the 100 clusters except Isolation Buffer, which treats about 21 under queen neighbors and 38 under rook. The budgets therefore differ, which means the results compare the designs as defined and not at equal cost.

- **Question: Which designs are random?** All except Checkerboard, which is fixed. High Incidence Focus varies only through the random tie-breaking in incidence ranks.
:::

## Guided saturation had lower error than SRS under control only spillover {data-menu-title="Grid accuracy" data-footer-part="Part II - Simulation Results"}

::: {.columns}
::: {.column width="56%"}
<table class="deck" style="font-size:0.78em;"><thead><tr><th>Design</th><th>Control only</th><th>Both arms</th></tr></thead><tbody>
<tr><td style="text-align:left">Incidence-Guided Saturation</td><td class="better">0.63</td><td class="worse">1.08</td></tr>
<tr><td style="text-align:left">Isolation Buffer</td><td class="better">0.74</td><td class="worse">3.80</td></tr>
<tr><td style="text-align:left">Balanced Quartiles</td><td class="same">1.02</td><td class="same">0.99</td></tr>
<tr><td style="text-align:left">High Incidence Focus</td><td class="worse">1.53</td><td class="worse">3.82</td></tr>
<tr><td style="text-align:left">2×2 Blocking</td><td class="worse">2.68</td><td class="worse">1.47</td></tr>
<tr><td style="text-align:left">Checkerboard</td><td class="worse">9.84</td><td class="worse">1.47</td></tr>
<tr><td style="text-align:left">SRS (MSE)</td><td>0.215</td><td>0.042</td></tr>
</tbody></table>
<p class="fig-note">Ratios of MSE to SRS at β = 1 with queen weights. Each design is paired with SRS on the same incidence surface and parameter setting; the 95% interval is for the mean ratio over the 50 pairs. Blue is lower, orange is higher, and grey means the interval includes 1. Pooled coverage was 0.946–0.950 across designs.</p>
:::
::: {.column width="44%"}
<div class="card"><strong>Control only</strong><br/>Guided saturation and Saturation Quadrants had 36.9% and 36.7% lower paired MSE than SRS. Isolation Buffer had 25.7% lower MSE (it treats fewer clusters).</div>
<div class="card navy" style="margin-top:0.5em;"><strong>Both arms</strong><br/>Guided saturation had 8.3% higher paired MSE. Balanced Quartiles was close to SRS. No design was detectably better than SRS.</div>
<div class="card amber" style="margin-top:0.5em;">Guided saturation's cost under both arms is smaller than its gain under control only.</div>
:::
:::

::: {.notes}
[1.25 min | running 9.5]

- In simulation, the grid is a 10×10 array of 100 clusters. We simulate incidence in three ways, two of them at two strengths: random values with no spatial pattern, spatially clustered values, and Poisson death counts that are also spatially clustered. We also vary specified values of spatial dependence and the spillover effects. Results shown here are at a treatment effect of one.

- The table shows each design's MSE as a ratio to SRS under queen neighbors, paired on the same incidence surface and settings. Blue cells are lower than SRS, orange cells are higher, and grey cells show no detectable difference, where the intervals included 1.

- Under control only spillover, incidence-guided saturation had 36.9% lower MSE than SRS. Isolation Buffer was also lower, although it treats fewer clusters.

- Under both-arms spillover, guided saturation had 8.3% higher MSE and no design was detectably better than SRS. That cost is smaller than the 36.9% gain under control only.

-----

- **Question: How many assignments and incidence maps sit behind each ratio?** Each scenario has 25 assignments on each of 10 incidence maps. Each ratio is paired over 50 configuration-by-surface units, and guided saturation's control-only interval was 34.5 to 39.2 percent lower.
- **Question: What were the mean MSEs?** Under control only, guided saturation's mean MSE was 0.135 versus 0.215 for SRS.
- **Question: How exactly was incidence generated?** Independent uniform values; spatially autocorrelated values from a spatial filter with ρ_X of 0.20 or 0.50; and Poisson death counts from a spatially autocorrelated log-rate surface with the same two strengths. All are rank-normalized to the 0 to 1 scale, with a base rate of 35 per 100,000. This gives five configurations, and none changed the design ranking.
- **Question: Why does Checkerboard do so badly under control only spillover?** Its spillover covariate is a linear combination of the intercept and treatment at every interior cluster, which means only boundary clusters separate spillover from treatment. Its pooled MSE rose from 0.062 under both arms to 2.111 under control only, almost entirely variance.
- **Question: Do the intervals cover?** Pooled t-interval coverage was 0.946 to 0.950 across designs, and 0.942 to 0.951 across individual regime cells.
- **Question: Does this depend on rook versus queen neighbors?** Under rook neighbors the saturation designs had 23 to 24 percent lower control-only MSE and 3 to 5 percent higher both-arms MSE. Isolation Buffer's control-only MSE was 5.8 percent higher than SRS under rook.

:::

## On the grid, guided saturation reduced allocation risk under control only spillover {data-menu-title="Grid allocation risk" data-footer-part="Part II - Simulation Results"}

<img src="../figures/standalone_allocation_grid.png" alt="Assignment-specific error relative to simple random sampling on the grid, by design and spillover regime" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:600px!important;object-fit:contain">

<p class="fig-note">Error across assignments relative to the average SRS assignment. Thin line: 5th–95th percentile. Box: middle half. Circle: mean.</p>

- Under control only spillover, the worst-decile error of guided saturation was 0.55 times that of SRS across the extreme grid settings, $\rho = 0$ or $0.5$ and $\psi = 0.5$ or $0.8$.
- Under both arms the worst-decile ratio was 1.07.

::: {.notes}
[0.75 min | running 10.25]

- A trial draws only one assignment, which means the spread of error across the possible assignments matters as well as the average. For each design, the box plots present the distribution of error of sampled assignments relative to the average SRS assignment.

- Under control only spillover, the worst 10 percent of guided saturation assignments had about half the error of the worst 10 percent of SRS assignments, across simulation settings of ρ of 0 or 0.5 and ψ of 0.5 or 0.8. However, under both-arms spillover, the worst-decile error for guided saturation was slightly greater than that of SRS.

-----

- **Question: Why do the means on this slide differ from the previous slide?** The allocation-risk study uses only the extreme combinations of ρ and ψ (200 units), and the previous slide pools the full grid (50 paired units), which means the two averages differ.
- **Question: How variable are SRS assignments themselves?** The worst 10 percent of SRS assignments had a mean conditional MSE 60 percent above that of the average SRS assignment (0.346 against 0.217).
- **Question: How reliable is the tail?** Under control only spillover, guided saturation's 90th-percentile and worst-decile values were below SRS in all 200 units. The worst-decile membership is less certain than the mean, because each assignment has finitely many simulated outcomes.
:::

## SUD deaths were identified from death certificates with a screening algorithm {data-menu-title="SUD case identification" data-footer-part="Part II - Case Study"}

::: {.columns}
::: {.column width="54%"}
<img src="../figures/fig_case_identification_deck.png" class="fig-full" style="max-height:755px;" alt="Death certificate exclusions and presumed sudden unexpected death counts">
:::
::: {.column width="46%"}
::: {.side-cards}
<div class="card"><strong>Validated algorithm.</strong> A published algorithm (Gan et al., 2019), validated against SUDDEN physician adjudication (Habib 2026), identified presumed SUD deaths from death certificates.</div>
<div class="card navy"><strong>Final SUD count.</strong> 23,523 deaths over 25,594,321 person-years (91.9 per 100,000). The corrected numerator includes heart-failure deaths judged to be sudden.</div>
:::
:::
:::

::: {.notes}
[0.25 min | running 10.5]

- Sudden unexpected death cases were identified from North Carolina death certificates for 2018 to 2021 with a validated screening algorithm. The final presumed sudden death count is about 23,500 over about 25.6 million person-years, which is approximately 92 cases per 100,000.

-----

- **Question: How does the algorithm work?** It starts from all 412,514 NC deaths in 2018–2021 and keeps 111,665 among adults aged 18–64. It excludes deaths in hospitals, hospice, nursing homes and other institutions, then suicides, homicides, accidents and expected cancer deaths. Habib's version also excludes COVID-19 and chronic end-stage causes such as cirrhosis, and heart and renal failure.
- **Question: Why include heart-failure deaths?** Habib's earlier numerator excluded them as presumed non-sudden. The corrected numerator includes the heart-failure deaths judged to be sudden, which makes the total larger. The case study uses the corrected numerator.
- **Question: Has the algorithm been validated?** Habib reports validation against the SUDDEN study, where physician panels adjudicated cases from health records, EMS and death-certificate reports. Habib also notes the algorithm does not have perfect sensitivity and specificity. The validation applies to the algorithm as Habib ran it, before the heart-failure correction.
- **Question: Why is the North Carolina rate (92 per 100,000) higher than national estimates?** The sources differ in case definition, age range and period, and the chapter does not quantify how much each difference contributes.
- **Question: Can the data be shared?** The county death-certificate data are restricted under IRB protocol 14-2036, and we report only 58-cluster summaries.
:::

## SUD incidence in North Carolina is heterogeneous in space and time {data-menu-title="Incidence maps" data-footer-part="Part II - Case Study"}

<img src="../figures/nc_planning_map_deck.png" class="fig-full" style="max-height:780px;" alt="Pooled service-area incidence, four fixed regions and yearly maps">

<p class="fig-note">Adults aged 18–64, 2018–2021. A and C share the same scale.</p>

::: {.notes}
[0.75 min | running 11.25]

- We now transition from the simulated grid to the North Carolina case study, where prior incidence is observed and varies across the region. Panel A shows the pooled SUD rates for the college service areas, ranging from about 45 to 195 per 100,000.

- Panel B shows the statewide map segmented into four regions for the saturation designs. Panel C shows the progression of these rates from year to year, which gives us several variations of incidence data. We also adapted the candidate designs from the grid to this irregular map for further analysis.

-----

- **Question: How were the four regions chosen?** By k-means clustering on the cluster coordinates, repeated 250 times, keeping the partition that best balanced compactness, population, number of clusters and number of counties. Outcomes were not used.
- **Question: How were rates built for each year?** County death counts and population denominators were assigned to each college's primary service area, and the rate is deaths divided by population for that cluster and year. Pooled rates divide summed deaths by summed person-years.
- **Question: Why use annual rates and not the pooled rates?** Each year is a separate planning input, because a real trial would use the most recent data. The pooled rates describe the geography.
- **Question: How were the designs adapted to the map?** Checkerboard becomes a greedy alternation on the college adjacency graph, and 2×2 Blocking becomes spatial blocking with 14 groups per year. The saturation designs use the four fixed regions. The same model is fit for every design. See the backup "How the designs were adapted to the North Carolina map".
:::

## With full participation, guided saturation had lower error than SRS under control only spillover {data-menu-title="Annual accuracy" data-footer-part="Part II - Case Study"}

<img src="../figures/standalone_annual_accuracy.png" class="fig-full" style="max-height:610px;" alt="Yearly mean squared error relative to simple random sampling by spillover regime and design">

<p class="fig-note">Yearly and pooled (four-year mean) mean squared error at β = 1 relative to SRS, with all 58 clusters participating. Ratios below 1 indicate lower error.</p>

- **Control only.** Guided saturation had 21.1% to 29.9% lower MSE than SRS across years (26% pooled).
- **Both arms.** Guided saturation, Balanced Quartiles and SRS had similar error. Checkerboard and Isolation Buffer had about 2.8 and 3.7 times the SRS error.

::: {.notes}
[0.75 min | running 12]

- This is the first case-study result, with all 58 colleges participating. The heat map shows each design's yearly MSE relative to SRS at a treatment effect of one, where values below one mean lower error than SRS. Under control only spillover, guided saturation had 21.1% to 29.9% lower MSE than SRS in every year, about 26% lower pooled across the four years, and Saturation Quadrants was similar at 27.4% lower on average.

- Under both-arms spillover, guided saturation and Balanced Quartiles were close to SRS. Checkerboard and Isolation Buffer had about 2.8 and 3.7 times the error of SRS.

-----

- **Question: Why do Checkerboard and Isolation Buffer do poorly in North Carolina?** Both stay worse than SRS under both arms at every participation level. Isolation Buffer treats only about 16 of the 58 colleges and Checkerboard treats 27. Checkerboard's treatment effect is identifiable on this irregular graph, but the treatment and spillover effects separate weakly, which makes its estimates imprecise. The chapter does not isolate how much of Isolation Buffer's gap comes from treating fewer colleges.
- **Question: Why are Checkerboard's and Isolation Buffer's values the same every year?** Their assignments don't use annual incidence, which means only the SRS comparison and the noise change, and the ratios do not move by year.
- **Question: High Incidence Focus looks as good as or better than SRS in North Carolina but was about four times worse on the grid. Which do we believe?** On the grid, outcomes depend on incidence (τ = 1) and the fit adjusts for it, which leaves little treatment variation independent of incidence. In the North Carolina primary analysis τ = 0 and incidence is omitted from the fit. Its assignment is a single fixed one, which means its validity rests on the outcome model alone. In the matched sensitivity analysis with τ = 1, its MSE rose 3.68 to 4.44 times under both arms and 1.42 to 2.52 times under control only.
- **Question: How much of the population does High Incidence Focus treat?** It treats 29 of 58 colleges but only about 22 to 24 percent of working-age adults and 35 percent of deaths. High-incidence clusters tend to be rural, low-population areas, which means treating the highest-rate colleges reaches relatively few people.
- **Question: How did the other designs do under control only spillover?** Pooled across years, Balanced Quartiles was 0.95 of SRS, Isolation Buffer 0.93, High Incidence Focus 1.02 and 2×2 Blocking 1.16. High Incidence Focus (0.70 to 1.40) and 2×2 Blocking (1.00 to 1.42) varied by year.
- **Question: What was the both-arms MSE?** SRS was 0.076 and guided saturation ranged from 0.074 to 0.077 across the years.
:::

## In North Carolina, guided saturation reduced allocation risk under control only spillover {data-menu-title="Allocation risk" data-footer-part="Part II - Case Study"}

<img src="../figures/standalone_allocation_nc.png" alt="Assignment-specific error relative to simple random sampling in the North Carolina case study, by design and spillover regime" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:705px!important;object-fit:contain">

<p class="fig-note">Error across assignments relative to the average SRS assignment. Thin line: 5th–95th percentile. Box: middle half. Circle: mean.</p>

- Under control only spillover, the worst-decile error of guided saturation was 0.68 times that of SRS, consistent with the grid.
- Under both arms the ratio was 0.93, close to 1 as on the grid (1.07).

::: {.notes}
[0.5 min | running 12.5]

- This is the same allocation-risk comparison as on the grid, now on the North Carolina map. Under control only spillover, the worst 10 percent of guided saturation assignments had about two-thirds the error of the worst 10 percent of SRS assignments, which is consistent with the grid result.

- Under both arms the two designs were close, and that also agrees with the grid. Each worst 10 percent contains only ten sampled assignments, which means we treat these tail estimates as supporting evidence and not as definitive.

-----

- **Question: Which settings does this use?** Two refined settings, ρ = 0 and ρ = 0.5 with ψ = 0.8, simulated with more outcomes per assignment to reduce noise in each assignment's estimated error. The randomized designs got 400 outcomes per assignment and single-assignment designs got 1,000. The assignments were the same, which means the number of sampled assignments did not grow.
- **Question: How reliable are the tail estimates?** With 100 sampled assignments each worst decile has ten draws. Worst-decile membership was flagged as uncertain in all 112 refinement settings for designs with more than one possible assignment. Under both arms the two halves of the outcomes selected largely different worst deciles (Jaccard index 0 to 0.25 for guided saturation), and 61 to 86 percent of the variance in estimated risk came from outcome noise.
- **Question: How large is the reduction across settings?** Under control only spillover, guided saturation's worst-decile mean was 20.7 to 43.4 percent below SRS across the refined settings, and its 90th percentile was 20.8 to 38.6 percent below.
- **Question: Do Checkerboard and High Incidence Focus have a spread?** No. Each has only one possible assignment in this setting, which means its 90th percentile and worst decile equal its conditional mean MSE, and that equality does not imply low error.
:::

## The number of colleges needed for 80% power depends on the spillover regime and effect size {data-menu-title="Power" data-footer-part="Part II - Case Study"}

<img src="../figures/prelim2_main_colleges_needed.png" alt="Colleges needed for 80% power under two spillover regimes and selected effects" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:625px!important;object-fit:contain">

<p class="fig-note">Control only uses β = 1.5 because no design reached 80% power at β = 1.</p>

::: {style="font-size:0.9em;"}
- Under both arms at β = 1, most designs needed 35 to 37 colleges. Checkerboard and Isolation Buffer did not reach 80% power with all 58.

- Under control only spillover, power at β = 1 with all 58 colleges was 51.8% for SRS and 63.3% for guided saturation. At β = 1.5, guided saturation needed 28 colleges for 80% power and SRS needed 32.

:::

::: {.notes}
[0.75 min | running 13.25]

- The figure shows how many participating colleges are needed for 80 percent power. Under both arms spillover at an effect of one, most designs need 35 to 37 colleges, and Checkerboard and Isolation Buffer do not reach 80 percent power even with all 58.

- Under control only spillover, even all 58 colleges do not reach 80 percent power at an effect of one, with 51.8% for SRS and 63.3% for guided saturation, which is why the right panel shows an effect of 1.5. At 1.5, guided saturation needs 28 colleges and SRS needs 32.

-----

- **Question: Why do the two panels use different effect sizes?** Under control only spillover no design reached 80 percent power at an effect of one with all 58 colleges, which means that panel uses 1.5, where the saturation designs reach it with 28 colleges.
- **Question: What do the bars, whiskers, light bars and parenthetical numbers show?** Bars are means over the four planning years and whiskers are the range. Light bars drawn at 58 mark designs that did not reach 80 percent power with all 58 colleges in at least one year, and the number in parentheses gives how many of the four years that happened.
- **Question: What settings does the figure assume?** Random volunteering, ρ = 0.5 and ψ = 0.8β.
- **Question: Why does more participation help so little under control only spillover?** Power rose slowly beyond about 40 colleges. When nearly every college participates, nearly every control has a treated neighbor, which means spillover exposure varies little and is hard to separate from treatment. Non-participating neighbors restore some of that variation, as do the saturation designs.
- **Question: Why is ψ tied to β?** Spillover scales with the effect (ψ = κβ with κ of 0.5 or 0.8), which means an intervention with no effect has no spillover, as the size calculation at β = 0 requires, and the ratio of spillover to direct effect stays the same along each power curve.
- **Question: What does an effect of one mean in practice?** See the backup on college-level effects: one college-level standard deviation is about 0.3 standard deviations per professional with 25 professionals and an intraclass correlation of 0.05.
- **Question: How did the other designs do under control only at an effect of 1.5?** High Incidence Focus needed 30, Balanced Quartiles 31, and SRS 32. 2×2 Blocking and Isolation Buffer failed to reach 80 percent power with 58 colleges in one of the four years, and Checkerboard in all four.
:::

## When fewer colleges participate in the trial, the advantage of saturation designs shrinks {data-menu-title="Participation" data-footer-part="Part II - Case Study"}

::: {.columns}
::: {.column width="67%"}
<img src="../figures/standalone_participation_power.png" class="fig-full" style="max-height:825px;" alt="Power by number of colleges under the two spillover regimes">
:::
::: {.column width="33%"}
<table class="deck"><thead><tr><th>Colleges</th><th>Guided saturation error vs SRS</th></tr></thead><tbody>
<tr><td>58</td><td>22% lower</td></tr>
<tr><td>40</td><td>9% lower</td></tr>
<tr><td>29</td><td>5% lower</td></tr>
<tr><td>20</td><td>1% lower</td></tr>
</tbody></table>
<p class="fig-note">Control only, β = 1. The table averages ρ ∈ {0, 0.5}, two spillover strengths and four planning years. The plot fixes ρ = 0.5 and ψ = 0.8β. Bands show the range across years. The dashed line marks 80% power.</p>
<div class="card navy take-corner"><strong>Takeaway.</strong> Under control only spillover, the error advantage of guided saturation over SRS fell from 22% with all 58 colleges to 1% with 20.</div>
:::
:::

::: {.notes}
[0.75 min | running 14]

- The plots show power by the number of participating colleges, and the table shows guided saturation's error advantage over SRS under control only spillover. With all 58 colleges the advantage was 22 percent, averaged over both ρ values and spillover strengths, which differs from the 26 percent in the primary setting on the earlier slide. It progressively shrank down to a 1 percent advantage with 20 participating colleges.

- This advantage shrinks with fewer participants because colleges that do not participate leave some controls with untreated neighbors. That variation is what saturation designs otherwise create.

-----

- **Question: What does this mean for a trial with 20 to 30 colleges?** The saturation advantage was 4 to 5 percent with 29 colleges and about 1 percent with 20, which leaves room to weigh logistics and incidence targeting.
- **Question: How were participating colleges chosen?** At random in the main analysis, with the same random subsets shared by every design and year. In a sensitivity analysis higher-incidence colleges were more likely to volunteer, and the advantage over SRS was then 2 percent or lower with 20 to 29 colleges.
- **Question: How do the other designs do with fewer colleges?** Under both arms Checkerboard and Isolation Buffer stayed worse than SRS at every number of colleges, and the rank-based designs were within 2 percent of SRS, except High Incidence Focus with 40 and 58 colleges (4 and 8 percent below).
- **Question: What do the table and plot average over?** The table averages ρ of 0 and 0.5, both spillover strengths and the four planning years. The plot fixes ρ at 0.5 and ψ at 0.8β, with bands showing the range across years and the dashed line marking 80 percent power.
- **Question: If the treatment budget is small, should treated colleges be spread apart or grouped?** Not spread apart: in a fixed-budget experiment with 25 treated colleges, spread-apart layouts had about 2.6 times the direct-effect MSE of SRS. Saturation designs were the safe choice (backup on fixed-budget layouts).
:::

## Investigators should consider saturation designs when spillover primarily reaches control clusters {.long-title data-menu-title="Take-home" data-footer-part="Part II - Discussion"}

<div class="take-blue" style="font-size: 0.98em; padding: 0.85em 1em; margin: 0.6em 0 1.1em;">With most colleges participating and spillover reaching mainly controls, both saturation designs beat SRS.</div>

::: {.cards .two .take-cards style="font-size: 1.12em; align-items: stretch; min-height: 400px;"}
::: {.card style="padding: 0.8em 1.1em;"}
<h3>Control only</h3>

- Guided saturation lowered MSE relative to SRS by 36.9% on the grid and by 21% to 30% in North Carolina.
- Its worst-decile error in North Carolina was 0.68 times that of SRS.
- At β = 1.5, 80% power needed 28 colleges for guided saturation and 32 for SRS.
:::
::: {.card .navy style="padding: 0.8em 1.1em;"}
<h3>Both arms</h3>

- No design was detectably better than SRS.
- SRS and the saturation designs are both reasonable.
:::
:::

::: {.notes}
[0.75 min | running 14.75]

- Our overall guidance depends on how many colleges participate and where spillover goes. When most colleges participate and spillover reaches mainly the untreated colleges, guided saturation had lower error and lower allocation risk than SRS, on the grid and in North Carolina. When spillover reaches both arms, no design was detectably better than SRS.

- The number of colleges matters too. At an effect of 1.5 under control only spillover, guided saturation needed 28 colleges and SRS needed 32, and with 30 or fewer colleges the saturation advantage was 5 percent or less.

-----

- **Question: What were the numbers behind the take-home?** Under control only, guided saturation lowered grid MSE by 36.9% and North Carolina MSE by 21.1% to 29.9%, and its worst-decile error was 0.68 times that of SRS in the refined settings ($\rho = 0$ and $0.5$, $\psi = 0.8$). Under both arms it had 8.3% higher grid MSE and was within about 3 percent of SRS in North Carolina.
- **Question: What should a trial team do if they do not know which spillover regime holds?** Ask which regime is plausible and how many colleges are likely to join. When spillover mainly reaches controls and most colleges join, consider the two saturation designs first. When it reaches both arms, SRS and the saturation designs are reasonable choices.
- **Question: Why does guided saturation use incidence if Saturation Quadrants performs the same?** Their pooled MSE was similar (0.090 and 0.091), which suggests the saturation structure accounts for most of the gain. Incidence guidance places more treatment in higher-incidence regions when regions differ. In North Carolina the regions differ little, and guided saturation treated 51.1 percent of summed rates against 50.4 percent.
- **Question: What about the other designs?** Checkerboard and 2×2 Blocking did not improve on SRS on the grid. High Incidence Focus uses a fixed assignment and relies on the outcome model. Isolation Buffer had 25.7 percent lower control-only grid error but treats fewer clusters (about 21 of 100 on the grid and 16 of 58 in North Carolina) and was about 3.8 times SRS under both arms. All of these results assume queen neighbors and the true exposure form.
- **Question: Is the comparison fair to Isolation Buffer?** It compares the designs as specified, not at equal cost, and the number treated is part of each design.

<!-- Chapter 3 lines 488 and 597–605. -->
:::

## Design guidance depends on model assumptions and an intermediate endpoint {data-menu-title="Limitations and next steps" data-footer-part="Part II - Discussion"}

::: {.columns style="font-size: 1.15em; margin-top: 0.4em;"}
::: {.column width="50%"}
### Limitations

- Treatment estimates are biased if the fitted model omits the spillover term.
- Historical incidence is treated as fixed, and the education score is an intermediate endpoint without observed data.
- Neighbor definitions only approximate how the intervention propagates.
:::
::: {.column width="50%"}
### Left to the investigators

- Define the education endpoint, its assessment, and participants.
- Determine the spillover mechanism and how it propagates.
- Size the trial for treatment budgets and intervention strength.
- Use future SUD rates to follow long-term impact and estimate the incidence association.
:::
:::

<p class="fig-note">The guidance largely held under conditional autoregressive (CAR) models, Bayesian spatial lag, and rook neighbors.</p>

::: {.notes}
[0.75 min | running 15.5]

- Our guidance has limits. The simulations fit the correct spillover term, and omitting it biased the treatment estimates. Historical incidence is treated as fixed, and the education score is an intermediate endpoint with no observed data. Neighbor definitions also only approximate how the intervention propagates, for example whether colleges across water count as neighbors.

- Several next steps belong to the investigators: defining the education endpoint and how it is assessed, deciding who participates, and determining how spillover spreads. The trial size then depends on the treatment budget and the strength of the intervention. Finally, future SUD rates could be used to follow long-term impact and to estimate the incidence association parameter.

-----

- **Question: What happens if the spillover form is wrong?** The primary fit includes the true exposure form. When the spillover term is omitted on the grid, bias at a treatment effect of one ranged from −0.400 to −0.121 and coverage from 0.536 to 0.907. A different exposure form or neighbor definition from the generator remains open.
- **Question: What about neighbors across water or other barriers?** Queen neighbors share an edge or a corner, and rook neighbors share only an edge. Whether colleges across water or a county line interact is for the investigators to decide, and the guidance was largely the same under rook neighbors.
- **Question: Do other spatial models change the guidance?** It largely held with conditional autoregressive (CAR) models, a Bayesian spatial lag model, and rook neighbors. A Bayesian CAR fit to strongly dependent spatial lag data lost the saturation advantage.
- **Question: How certain are the worst-decile estimates?** They use relatively few allocations, and worst-decile membership was uncertain in all 112 refinement settings (Jaccard overlap 0 to 0.25, with 61 to 86 percent of the variance from outcome noise).
- **Question: What should the trial team decide first?** The education endpoint and who is assessed, how the program spreads, how many colleges would join, and whether to target rates or deaths.

<!-- Chapter 3 lines 597–629. -->
:::

<!-- PRELIM-BACKUP-START: Part II backup slides follow; the combined deck adds one divider before them. -->

## {.section-divider data-background-color="#13294B" data-menu-title="Backup - Part II" data-footer-part="Backup - Part II"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Backup &middot; Part II</span>
Spatial CRT - Incidence
<span class="divider-sub">Part II supporting methodology and results</span>
</div>
:::

::: {.notes}
Backup slides for Part II, grouped by topic: designs, model and setup, grid results, what if the model is wrong, inference, and case-study planning. Each slide's note begins with the question it answers.
:::

## Backup &middot; Design rules for saturation and incidence balance {.backup-slide data-menu-title="B: Design rules, saturation and balance" data-footer-part="Backup - Part II"}

| Design | Grid rule | North Carolina rule | Treated, grid / NC |
|:-----------------------|:--------------------------------|:-----------------------------------|----------------:|
| Incidence-Guided Saturation | Rank four quadrants by mean incidence. Randomize at 80%, 60%, 40% and 20% in rank order. | Rank four fixed regions by their mean annual-rate rank. Use the same treatment percentages. | 50 / 29 |
| Saturation Quadrants | Assign the same percentages to four quadrants in random order. | Assign the same percentages to four fixed regions in random order. | 50 / 29.03 |
| Balanced Quartiles | Rank incidence and treat half per quartile, with two extra treatments assigned at random. | Stratify by annual-rate quartile. Randomize within strata with 29 treated in all. | 50 / 29 |
| Balanced Halves | Split by incidence rank and treat 25 at random per half. | Split by annual-rate rank. Treat 14 at random in one half and 15 in the other. | 50 / 29 |

<p class="fig-note">Budgets use queen neighbors. Decimal counts are averages across assignments.</p>

::: {.notes}
- **Question: What is the difference between guided and unguided saturation, and between quartile and half stratification?** Incidence-Guided Saturation ranks four regions by mean incidence and assigns 80, 60, 40 and 20 percent in rank order, while Saturation Quadrants assigns the same percentages in random order. Balanced Quartiles stratifies by incidence into four strata and treats half of each, with two extra treatments assigned at random, and Balanced Halves splits at the median and treats 25 per half. In North Carolina the same rules use four fixed regions and annual rate quartiles, with 29 treated.

- **Question: Why not constrain randomization on incidence?** We compared balance by stratification rather than searching all balanced allocations. Balanced Quartiles and Balanced Halves showed no detectable difference from SRS in mean MSE within either regime. This does not test all covariate-constrained schemes, and a rule that constrains both incidence and exposure is a possible extension.

<!-- Chapter 3 lines 101–131, 412–439, 795–799 and 894–895. See also make_prelim_part2_backup_figures.R, B1. -->
:::

## Backup &middot; Design rules for targeting, spacing and SRS {.backup-slide data-menu-title="B: Design rules, targeting and spacing" data-footer-part="Backup - Part II"}

| Design | Grid rule | North Carolina rule | Treated, grid / NC |
|:-----------------------|:--------------------------------|:-----------------------------------|----------------:|
| Isolation Buffer | Draw one cluster at a time and exclude its neighbors from later draws. | Use the same rule on the service-area adjacency graph. | 21.4 / 15.89 |
| High Incidence Focus | Treat the 50 highest incidence ranks. | Treat the 29 highest annual incidence rates. | 50 / 29 |
| 2×2 Blocking | Form 25 blocks of four. Assign two treatments at random per block. | Form 14 nearby groups using geography, rank and population. Treat about half in each group at random. | 50 / 27–31 |
| Checkerboard | Treat alternating grid cells. | Visit the most connected clusters first. Assign each cluster to the arm with fewer assigned neighbors. | 50 / 27 |
| Simple Random Sampling | Treat 50 of 100 at random. | Treat 29 of 58 at random. | 50 / 29 |

<p class="fig-note">Budgets use queen neighbors. Decimal counts are averages across assignments.</p>

::: {.notes}
- **Question: What are the rules for the targeting and spacing designs?** Isolation Buffer draws clusters one at a time and excludes their neighbors from later draws. High Incidence Focus treats the highest incidence ranks, 50 on the grid and 29 in North Carolina. 2×2 Blocking assigns half of each block or nearby group at random. Checkerboard alternates treatment across neighbors. SRS treats half at random.

- **Question: Did the designs have equal treatment budgets?** No. The number treated is part of each design. Isolation Buffer treats about 21 clusters on the queen grid and about 16 colleges in North Carolina, most other rules treat 50 on the grid and about 29 in North Carolina, North Carolina's Checkerboard treats 27, and the blocking budget varies by year. The comparison is of the designs as specified, and an equal-cost comparison would hold the number treated fixed.

- **Question: Why does Isolation Buffer treat so few?** It chooses clusters one at a time at random from those that are neither treated nor adjacent to a treated cluster, until none remain. Under queen contiguity on a 10 × 10 grid, no more than 25 clusters can be treated without two treated clusters touching.

<!-- Chapter 3 lines 101–131, 412–439, 795–799 and 894–895. See also make_prelim_part2_backup_figures.R, B1. -->
:::

## Backup &middot; Two additional designs vary saturation and balance {.backup-slide data-menu-title="B: Design variants" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b02.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Grid mean squared error and interval coverage for all eight designs and simple random sampling, by spillover regime">


::: {.notes}
- **Question: Why were Saturation Quadrants and Balanced Halves included?** They test whether the gain comes from using incidence or from the structure of the design. Saturation Quadrants assigns the same saturation targets in random region order, and Balanced Halves splits the incidence ranks into two strata instead of four. Over both regimes the pooled MSE was 0.090 for Saturation Quadrants and 0.091 for Incidence-Guided Saturation, which suggests the saturation structure accounts for much of the gain. The comparison did not establish equivalence.

<!-- II-B2 -->
:::

## Backup &middot; How the designs were adapted to the North Carolina map {.backup-slide data-menu-title="B: NC adaptations" data-footer-part="Backup - Part II"}

<img src="../figures/nc_adaptations_deck.png" alt="Example assignments for six designs and simple random sampling in North Carolina, each with its adaptation rule" style="display:block;margin:10px auto 0;width:auto!important;height:auto!important;max-width:100%;max-height:800px!important;object-fit:contain">

<p class="fig-note">Example assignments on the 2018 service-area map. Blue indicates treatment.</p>

::: {.notes}
- **Question: How was each design adapted to the irregular map?** Every design keeps its grid name, and the rules were fixed before comparing results. Checkerboard visits clusters from most to fewest neighbors and gives each the arm held by fewer of its already-assigned neighbors, which approximates the strict interspersion of the grid checkerboard. High Incidence Focus treats the 29 highest annual-rate clusters. Isolation Buffer draws a greedy random maximal independent set on the college adjacency graph. SRS treats a random 29 of 58, and Balanced Quartiles and Balanced Halves stratify annual rate ranks and treat 29 overall. 2×2 Blocking becomes spatial blocking: each year, 14 groups of similar nearby clusters from k-means on the coordinates, incidence rank and log population, with half of each group treated at random. The two saturation designs use one fixed four-region partition for all years. The same treatment and spillover model is fit for every design.
- **Question: How much of the population do the treated colleges reach?** See the population-reach backup. High Incidence Focus reaches about 22–24 percent of working-age adults and Isolation Buffer about 27 percent, while the other designs reach roughly 45–55 percent.
- **Question: Did the designs treat the same number of colleges?** No. Most treat 29 of 58, Checkerboard treats 27, 2×2 Blocking treats 27 to 31 depending on the year, and Isolation Buffer treats about 16.
:::

## Backup &middot; Wider saturation spreads help under control only spillover {.backup-slide data-menu-title="B: Saturation spreads" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b07.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="MSE relative to simple random sampling across saturation spreads and equal-size grid partitions">

<p class="fig-note">Equal-size grid regions, pooled over five values of $\beta$. The trial team proposed four equal regions. This sensitivity analysis varies the number of regions and the spread between the treatment shares.</p>

::: {.notes}
- **Question: Why saturation shares of 80, 60, 40 and 20 percent and four regions?** The trial team proposed four equal regions with those shares, and the design performed well in the main simulations. Under control only spillover, widening the targets from 60/40 to 90/10 lowered MSE for every number of regions. Pooled over the five β values, at 90/10 the MSE relative to SRS was 0.55 for halves, 0.59 for quadrants, 0.77 for ten regions and 1.05 for 25 blocks, compared with 0.67 for the original design. Under both arms, widening raised the ratio from 1.00 to 1.22 for quadrants and from 0.98 to 1.94 for halves, which means the preferred spread depends on which regime the trial expects.

<!-- II-B7 -->
:::

## Backup &middot; Guided saturation targets more incidence where regions differ {.backup-slide data-menu-title="B: Incidence targeting" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b08.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Regional incidence-rank spread against gain over random-order saturation in the share of summed local incidence rates assigned treatment">

<p class="fig-note">Vertical axis: gain in the treated share of summed local incidence rates.</p>

::: {.notes}
- **Question: When does incidence guidance send more treatment to the high-burden areas?** When the regions differ in incidence. The vertical axis is the extra share of summed local incidence rates assigned to treatment, compared with random-order Saturation Quadrants. The grid gain averaged 2.1 to 3.1 percentage points across incidence patterns. North Carolina's regions had mean ranks between 24 and 34 among 58 colleges, which means guided saturation treated colleges holding 51.1 percent of summed rates, against 50.4 percent for random-order saturation. With unequal population sizes, a share of rates differs from a share of deaths.

<!-- II-B8 -->
:::

## Backup &middot; Simulation parameters for the grid study {.backup-slide data-menu-title="B: Simulation parameters" data-footer-part="Backup - Part II"}

<table class="deck param-table" style="font-size: 0.88em; margin-top: 0.5em;">
<thead><tr><th style="text-align:left">Condition</th><th style="text-align:left">Values</th></tr></thead>
<tbody>
<tr><td style="text-align:left">Study region</td><td style="text-align:left">10 × 10 grid of 100 clusters; queen neighbors (rook, edges only, as a sensitivity)</td></tr>
<tr><td style="text-align:left">How incidence varies across space</td><td style="text-align:left">Independent; spatially smooth ($\rho_X$ = 0.2, 0.5); Poisson counts ($\rho_X$ = 0.2, 0.5)</td></tr>
<tr><td style="text-align:left">Spatial dependence of outcomes, $\rho$</td><td style="text-align:left">0, 0.01, 0.2, 0.5</td></tr>
<tr><td style="text-align:left">Spillover magnitude, $\psi$</td><td style="text-align:left">0.5, 0.6, 0.7, 0.8</td></tr>
<tr><td style="text-align:left">Spillover regime</td><td style="text-align:left">Control only, both arms</td></tr>
<tr><td style="text-align:left">Treatment effect, $\beta$</td><td style="text-align:left">0.8, 1, 1.5, 2, 3 (results shown at $\beta = 1$)</td></tr>
<tr><td style="text-align:left">Replication</td><td style="text-align:left">10 incidence maps × 25 allocations and outcomes = 250 simulated trials per scenario</td></tr>
</tbody>
</table>

::: {.notes}
- **Question: What settings did the grid study cover?** A 10×10 grid of 100 clusters under queen neighbors, with rook as a sensitivity analysis. Incidence was independent, spatially smooth or Poisson counts, with two strengths (ρ_X = 0.2 and 0.5) for each of the last two, giving five configurations. ρ took the values 0, 0.01, 0.2 and 0.5, ψ took 0.5 to 0.8, and β took 0.8, 1, 1.5, 2 and 3, with β = 1 as the primary scenario. Each scenario used 10 incidence maps with 25 assignments each, which is 250 simulated trials.

- **Question: How many scenarios were run?** The full simulation crossed five values of β, five incidence configurations, two neighbor types, four values of ρ, four of ψ, two regimes and eight designs, which is 12,800 scenarios. With SRS added the benchmark reached 14,400 scenarios.

- **Question: Do the designs see the same data?** Within a block, all designs share the same noise vectors and incidence surfaces (common random numbers), which makes the comparisons paired.
:::

## Backup &middot; Spillover reaches controls or both arms and grows with the share of treated neighbors {.backup-slide data-menu-title="B: Spillover regimes" data-footer-part="Backup - Part II"}

<img src="../figures/fig_spillover_regimes.png" class="fig-full" style="max-height:500px;" alt="Spillover across the same assignment under the two regimes">

- **Control only:** untreated clusters gain from treated neighbors
- **Both arms:** treated clusters can also gain from spillover
- **Proportional exposure:** a cluster's gain grows with the share of its neighbors that are treated

<div class="callout-center">This study uses queen (edge and corner) neighbors; Part I used rook (edge only)</div>

::: {.notes}
- **Question: What are the two spillover regimes, and what changed from Part I?** Under control only, untreated clusters gain from treated neighbors, and under both arms treated clusters can also gain. The figure shows the same assignment under each, and each amber circle marks a cluster that gains from treated neighbors. Part I used binary exposure (adjacency to one treated neighbor was enough) and rook neighbors. Part II uses proportional exposure, where a cluster's gain grows with the share of its neighbors that are treated, and queen neighbors that share an edge or a corner, with rook as a sensitivity analysis.

- **Question: Does the binary versus proportional choice change the conclusions?** It can. With "any treated neighbor" exposure, every Isolation Buffer control is exposed, which leaves its effect unidentified, and under control only spillover every design had some unidentified fits. The saturation designs were identified in 90–92% of fits, with MSE 0.70–0.71 of SRS when identified. The Exposure forms backup slide has the full table.

- **Question: Do the results depend on rook versus queen neighbors?** Queen is the primary definition and rook is a sensitivity analysis. Under rook neighbors, Checkerboard ties treatment to exposure and identifies β minus ψ instead of the two separately (see the Rook Checkerboard backup).
:::

## Backup &middot; What the incidence coefficient $\tau$ measures {.backup-slide data-menu-title="B: Incidence coefficient" data-footer-part="Backup - Part II"}

$$\mathbf{Y}=(\mathbf{I}-\rho\mathbf{W})^{-1}\bigl[\beta\mathbf{Z}+\psi\mathbf{S}(\mathbf{Z})+\tau\mathbf{X}+\boldsymbol\varepsilon\bigr]$$

With incidence scaled to 0–1, $\tau=1$ adds one residual standard deviation from the lowest to the highest incidence before spatial propagation.

::: {.notes}
- **Question: What does τ measure?** With incidence scaled from 0 to 1, τ is the change in the outcome, in residual standard deviations, from the lowest to the highest incidence before outcomes spread between neighbors. The grid sets τ = 1, which means the full incidence range adds as much to the linear predictor as own treatment does at β = 1. The primary North Carolina model uses τ = 0 and its hypothetical sensitivity analysis uses τ = 1.

- **Question: Does the value of τ change the design comparison?** Over τ equal to 0, 0.25, 0.5, 1 and 2, no design's mean MSE for β changed by more than 3.4 percent from its value at τ = 1.

<!-- II-B4 -->
:::

## Backup &middot; How $\rho$ spreads outcomes between neighboring clusters {.backup-slide data-menu-title="B: Spatial dependence" data-footer-part="Backup - Part II"}

<table class="deck" style="margin: 0.8em auto 0; font-size: 0.95em;">
<thead><tr><th style="text-align:center">$\rho$</th><th>Own outcome</th><th>Each queen neighbor</th><th>All clusters combined</th><th>Correlation of adjacent outcomes</th></tr></thead>
<tbody>
<tr><td style="text-align:center">0</td><td>1.000</td><td>0.000</td><td>1.00</td><td>0.000</td></tr>
<tr><td style="text-align:center">0.01</td><td>1.000</td><td>0.001</td><td>1.01</td><td>0.003</td></tr>
<tr><td style="text-align:center">0.2</td><td>1.005</td><td>0.028</td><td>1.25</td><td>0.059</td></tr>
<tr><td style="text-align:center">0.5</td><td>1.042</td><td>0.089</td><td>2.01</td><td>0.195</td></tr>
</tbody>
</table>
<p class="fig-note" style="text-align:center;">Change in outcomes after spatial spread from a one-unit change in the error of one interior cluster, on the 10×10 grid with row-standardized queen weights. Correlation assumes independent noise.</p>

<div class="callout-center" style="margin-top: 0.8em;">At $\rho = 0.01$, a change in one cluster barely reaches its neighbors (about 0.001 each). At $\rho = 0.5$, each queen neighbor rises by about 0.09, adjacent clusters have a correlation of about 0.20, and the change summed across the grid is about double.</div>

::: {.notes}
- **Question: How does $\rho$ spread outcomes between neighboring clusters, and how strong is $\rho = 0.5$?** The spatial multiplier $(\mathbf I-\rho\mathbf W)^{-1}$ passes a change in one cluster to its neighbors, and from them onward. With row-standardized queen weights on the 10×10 grid, $\rho = 0.01$ leaves neighboring outcomes essentially uncorrelated (0.003). $\rho = 0.5$ gives a correlation of about 0.20 between adjacent clusters and roughly doubles the total effect of any change across the grid. In the grid simulations, moving $\rho$ from 0 to 0.5 changed no design's MSE by more than 0.020 under queen neighbors.
:::

## Backup &middot; Under rook neighbors, Checkerboard cannot separate $\beta$ and $\psi$ {.backup-slide data-menu-title="B: Rook Checkerboard" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b11.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Rook checkerboard illustration with treated and control clusters and complementary treatment and exposure columns">


::: {.notes}
- **Question: Why does Checkerboard alias treatment and spillover under rook neighbors?** Rook neighbors share an edge. In Checkerboard, every rook neighbor of a treated cluster is a control and every neighbor of a control is treated, which means **WZ** = **1** − **Z**. Exposure and treatment are then collinear with the intercept, and the fitted treatment coefficient estimates β − ψ. At β = 1 the reported coverage for β was 0.162.

- **Question: Why is queen the primary neighbor definition?** Queen neighbors include corner contacts, which are plausible exposure routes between service areas. They also give Checkerboard a separate treatment coefficient, which means all six designs are compared on the same estimand. The rook results are reported in full as a sensitivity analysis.

<!-- II-B11 -->
:::

## Backup &middot; Eight-design paired comparisons with SRS {.backup-slide data-menu-title="B: Paired comparisons" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b03.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Paired MSE ratios to simple random sampling by design and spillover regime">

<p class="fig-note">Grid, queen neighbors, $\beta=1$. Holm adjustment within each regime.</p>

::: {.notes}
- **Question: How do all eight designs compare with SRS?** Each design's MSE is divided by the SRS mean in the same regime, which means values below one favor the named design. Under control only spillover, Incidence-Guided Saturation, Saturation Quadrants and Isolation Buffer had 36.9, 36.7 and 25.7 percent lower MSE than SRS, and under both arms guided saturation had 8.3 percent higher MSE. The comparisons use 50 independent configuration-by-incidence-surface units, with Holm adjustment within each regime.

- **Question: Are ten incidence surfaces per configuration enough?** The surface is the primary sampling unit, with 10 independent surfaces per configuration and 50 across the five configurations. We compute Monte Carlo standard errors from surface-level metrics and pair designs on the same surfaces. For the pooled MSE ordering at β = 1, every distinguishable adjacent pair favored the better design in at least 48 of 50 units. SRS and Balanced Quartiles were the close exception, with SRS lower in 29 of 50 units (p = 0.15).

<!-- II-B3 -->
:::

## Backup &middot; Mean and worst-decile error relative to SRS {.backup-slide data-menu-title="B: Average and tail error" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b09.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Mean and worst-decile MSE ratios for eight designs relative to simple random sampling on the grid and in North Carolina">


::: {.notes}
- **Question: How do all designs compare in average and worst-decile error?** Each column compares a design with the same measure under SRS. Under both arms, the grid mean ratio was 3.80 for Isolation Buffer and 3.81 for High Incidence Focus, and High Incidence Focus was 0.93 in North Carolina. The grid uses extreme ρ and ψ settings, and the North Carolina comparison uses ψ = 0.8 and four planning years.

- **Question: How firm are the worst-decile means?** They describe sampled assignments, and the assignments in the worst tenth can change when the simulated outcomes change. The treatment budgets also differ across designs.

<!-- II-B9 -->
:::

## Backup &middot; Pooled error changed little with treatment effect size {.backup-slide data-menu-title="B: Effect size" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b19.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:620px!important;object-fit:contain" alt="Mean squared error by treatment effect and design on queen and rook grids, pooled across spillover regimes">

<p class="fig-note">The plot pools both spillover regimes. Under control only spillover on the queen grid, Isolation Buffer had lower MSE at β = 3 (see the treatment effect size sensitivity analysis).</p>

::: {.notes}
- **Question: Does the treatment effect size change the results?** Little in the pooled comparison, which pools both regimes. On the queen grid under control only spillover, guided saturation's MSE rose from 0.131 to 0.182 as β went from 0.8 to 3, while Isolation Buffer stayed between 0.159 and 0.160. On the rook grid the gap narrowed and guided saturation kept the lower MSE.

- **Question: Why does guided saturation's error rise with β?** Error in the estimated spatial dependence can carry more error into the treatment coefficient at larger effects. For guided saturation that term's variance rose from 0.008 to 0.061 over this range, and for Isolation Buffer it stayed below 0.0002, since Isolation Buffer separates treated clusters. The rise was mainly variance, with squared bias at most 3 percent of MSE.

<!-- II-B19 -->
:::

## Backup &middot; High Incidence Focus is less accurate when incidence shifts the outcome {.backup-slide data-menu-title="B: High Incidence Focus" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b10.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="High Incidence Focus error relative to simple random sampling and its change in the case-study incidence sensitivity analysis">

::: {.notes}
- **Question: Why is High Incidence Focus four times worse than SRS on the grid but slightly better in North Carolina?** In the both-arms allocation-risk study its mean MSE was 3.81 times SRS on the grid and 0.93 times in North Carolina. The grid sets τ = 1 and the estimator adjusts for incidence. Treating the top half by incidence leaves little independent treatment variation after adjustment. North Carolina's primary simulation sets τ = 0 and omits incidence from the fit. In the matched sensitivity analysis with τ = 1 its MSE rose to 3.68 to 4.44 times its primary value under both arms and 1.42 to 2.52 times under control only. The North Carolina comparison used one possible assignment, and its inference rests on the outcome model.

<!-- II-B10 -->
:::

## Backup &middot; Every grid fit estimates $\tau$ {.backup-slide data-menu-title="B: Incidence precision" data-footer-part="Backup - Part II"}

<img src="../figures/standalone_incidence_rejection.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Incidence coefficient rejection rates under independent uniform incidence by design and spillover regime">

<p class="fig-note">Independent uniform incidence, queen neighbors, and the true spillover form. The dashed line is the nominal 5% rejection rate.</p>

::: {.notes}
- **Question: Which designs can estimate the incidence coefficient precisely?** Every grid fit includes incidence as a covariate. For independent uniform incidence and τ = 1, High Incidence Focus rejects τ = 0 in 29.3 to 30.3 percent of trials, against 81.1 to 81.9 percent for SRS, and its mean model standard error is 0.667 to 0.670 compared with 0.336 to 0.337. Treatment follows the incidence ranking, which leaves less independent variation to estimate the incidence association.

- **Question: Does τ affect the treatment estimate?** Changing τ moved a design's treatment-coefficient MSE by at most 3.4 percent from its value at τ = 1.

<!-- II-B5 -->
:::

## Backup &middot; Other forms of spillover {.backup-slide data-menu-title="B: Exposure forms" data-footer-part="Backup - Part II"}

<table class="deck">
<thead><tr><th style="text-align:left" rowspan="2">Design</th><th colspan="3">Both arms</th><th colspan="3">Control only</th></tr>
<tr><th>Share</th><th>Count</th><th>Any treated</th><th>Share</th><th>Count</th><th>Any treated</th></tr></thead>
<tbody>
<tr><td style="text-align:left">Checkerboard</td><td>2.97</td><td>1.78</td><td>1.07</td><td>3.09</td><td>1.41</td><td>n.i.</td></tr>
<tr><td style="text-align:left">High Incidence Focus</td><td>0.91</td><td>0.92</td><td>0.96</td><td>1.03</td><td>1.04</td><td>n.i.</td></tr>
<tr><td style="text-align:left">Isolation Buffer</td><td>3.82</td><td>3.84</td><td>n.i.</td><td>0.95</td><td>1.16</td><td>n.i.</td></tr>
<tr><td style="text-align:left">2×2 Blocking</td><td>1.04</td><td>1.03</td><td>1.00</td><td>1.17</td><td>1.07</td><td>n.i.</td></tr>
<tr><td style="text-align:left">Balanced Quartiles</td><td>1.01</td><td>1.01</td><td>1.00</td><td>0.99</td><td>0.99</td><td>n.i.</td></tr>
<tr><td style="text-align:left">Incidence-Guided Saturation</td><td>1.01</td><td>1.03</td><td>1.04</td><td>0.75</td><td>0.79</td><td>n.i.</td></tr>
</tbody>
</table>
<p class="fig-note">MSE relative to SRS, 58 colleges, $\tau = 0$. Share: proportion of neighbors treated, the form used elsewhere in this talk; this table uses τ = 0, so its Share column need not match the main-results ratios. Count: number of treated neighbors scaled by the mean number of neighbors (4.93). Any treated: 1 if any neighbor is treated. n.i.: not identified in every fit.</p>

- With "any treated neighbor", every Isolation Buffer control is exposed, which leaves its effect unidentified. Under control only, every design had some unidentified fits. The saturation designs were identified in 90–92% of fits, with MSE 0.70–0.71 of SRS when identified.

::: {.notes}
- **Question: Does the exposure form change the conclusions?** It can. With "any treated neighbor" exposure, every Isolation Buffer control is exposed, which leaves its effect unidentified, and under control only spillover every design had some unidentified fits. The saturation designs were identified in 90 to 92 percent of fits, with MSE 0.70 to 0.71 of SRS when identified. The proportional form is primary. The binary form removes exposure variation among controls, and the count form scales treated neighbors by the mean number of neighbors (4.93).

- **Question: Would the same form be used to generate and fit?** Yes. The case-study sensitivity analyses use the same form to generate and fit outcomes in each run. Fitting a different form from the generator remains an open question.

<!-- forms -->
:::

## Backup &middot; Omitting spillover biases treatment estimates in identifiable grid settings {.backup-slide data-menu-title="B: Omitted spillover" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b12.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Bias, mean squared error and interval coverage with and without the spillover term on rook and queen grids">


::: {.notes}
- **Question: What happens if the analyst omits the spillover term?** The non-oracle fit adjusts for incidence and omits the spillover covariate. In the identifiable comparisons, bias at a treatment effect of one ranged from −0.400 to −0.121 and coverage from 0.536 to 0.907. For rook Checkerboard, the primary fit drops the aliased spillover column, which means the two fits coincide. Incidence-Guided Saturation still had the smallest MSE among the six detailed designs under both neighbor types. Even when an omitted-variable fit gains precision, the bias can make its intervals misleading.

<!-- II-B12 -->
:::

## Backup &middot; Other spatial models give similar design guidance {.backup-slide data-menu-title="B: Spatial model sensitivity" data-footer-part="Backup - Part II"}

- **CAR (conditional autoregressive) models**: generating or fitting with CAR instead of the spatial lag model left the saturation designs at **0.76–0.82** of SRS's error under control only, and Checkerboard and Isolation Buffer worst under both arms
- **Bayesian spatial lag model**: posterior means correlated 0.999 with maximum likelihood, credible-interval coverage 94.6–95.3%, same design ordering
- **Exception**: a Bayesian CAR (Leroux prior) fitted to strongly dependent spatial lag data ($\rho = 0.5$) was biased by 0.14–0.22, covered 88–90%, and lost the saturation advantage; it assumes a different dependence structure from the one that generated the data

<p class="src">Leroux et al. 2000; Lee 2013 (CARBayes); LeSage and Pace 2009.</p>

::: {.notes}
- **Question: Does the design guidance depend on the spatial model?** Largely not. Generating or fitting with a maximum likelihood CAR model instead of the spatial lag model left the saturation designs at 0.76 to 0.82 of SRS's error under control only, with Checkerboard and Isolation Buffer worst under both arms. The Bayesian spatial lag posterior means correlated 0.999 with maximum likelihood, with credible-interval coverage of 94.6 to 95.3 percent and the same ordering.

- **Question: What was the exception?** A CAR model fitted to strongly dependent spatial lag data (ρ = 0.5) was biased. With maximum likelihood the bias was 0.110 under both arms and 0.205 under control only. A Bayesian CAR (Leroux prior) was biased by 0.14 to 0.22, covered 88 to 90 percent, and lost the saturation advantage. A CAR model assumes a different dependence structure from the one that generated the data (see the next backup).

<!-- car -->
:::

## Backup &middot; The spatial model changes what the treatment coefficient measures {.backup-slide data-menu-title="B: Treatment estimands" data-footer-part="Backup - Part II"}

<div class="take-home">The treatment coefficient has a different interpretation when the fitted model uses a different spatial dependence structure.</div>

::: {.cards .two}
::: {.card}
<h3>Spatial lag</h3>

Treatment enters the outcome before the spatial multiplier propagates it across clusters.
:::
::: {.card .navy}
<h3>Conditional autoregressive</h3>

Dependence enters through the errors. The treatment coefficient refers to the mean before adding those errors.
:::
:::

<p class="fig-note">North Carolina sensitivity analysis with 58 colleges, queen neighbors and β = 1.</p>

::: {.notes}
- **Question: Why is the CAR treatment coefficient biased on spatial lag data?** The spatial lag mean is (**I** − ρ**W**)⁻¹ applied to treatment, spillover and the rest, and a CAR model puts the dependence in the errors and fits the mean without the multiplier. On spatial lag data with ρ = 0.5 its treatment coefficient therefore targets a different quantity. With maximum likelihood, the bias relative to the spatial lag treatment coefficient was 0.110 under both arms and 0.205 under control only, and at most 0.005 when the CAR model was fit to CAR data.

<!-- II-B18 -->
:::

## Backup &middot; The adjusted $t$ interval holds coverage near 95% {.backup-slide data-menu-title="B: Interval coverage" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b16.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Coverage of four interval methods in the main North Carolina simulation and validation runs">

::: {.notes}
- **Question: Why use the adjusted t interval?** In the primary case study, coverage was 0.926 to 0.936 for the Wald interval, 0.932 to 0.941 for the t quantile alone, 0.935 to 0.944 for the degrees-of-freedom adjustment alone, and 0.941 to 0.949 for both together. The adjustment multiplies the standard error by the square root of N over N minus p, where p counts the fitted coefficients including the intercept and ρ. This is an approximation for a spatial lag model, as in linear regression and the HC1 estimator.

- **Question: Was the method chosen on the same fits used to report coverage?** Yes for the main case-study fits. The participation runs are new simulations that played no part in the choice, and in them coverage was 0.940 to 0.956 at β = 1. At the 5 percent nominal level the adjusted test rejected 4.4 to 5.6 percent of true nulls across all sample sizes, while the Wald test rejected 11 to 13 percent with 15 colleges. The range across individual simulation cells was wider, 0.937 to 0.962 for coverage and 3.9 to 7.7 percent for null rejection.

<!-- II-B16 -->
:::

## Backup &middot; Treating half the colleges does not always reach half the population {.backup-slide data-menu-title="B: Population reach" data-footer-part="Backup - Part II"}

| Design | Mean treated | 2018 | 2019 | 2020 | 2021 |
|---|---:|---:|---:|---:|---:|
| Incidence-Guided Saturation | 29.0 | 53%  |  45%  |  48%  |  52% |
| Balanced Quartiles | 29.0 | 49%  |  50%  |  51%  |  50% |
| High Incidence Focus | 29.0 | 22%  |  24%  |  23%  |  22% |
| Isolation Buffer | 15.9 | 27%  |  27%  |  27%  |  27% |
| 2×2 Blocking | 28.7 | 50%  |  55%  |  48%  |  50% |
| Checkerboard | 27.0 | 50%  |  50%  |  50%  |  51% |
| Simple Random Sampling | 29.0 | 50%  |  50%  |  50%  |  50% |

::: {.notes}
- **Question: Does treating half the colleges treat half the population?** Not always. The shares refer to adults aged 18–64 living in treated service areas. High Incidence Focus reaches about 22 to 24 percent, since high-incidence clusters tend to be in more rural, lower-population regions (SUD is measured among county residents, and counties are grouped into clusters by the college serving them), and Isolation Buffer about 27 percent because it treats about 16 colleges. The other designs reach roughly 45 to 55 percent.

<!-- reach -->
:::

## Backup &middot; Power by number of participating colleges {.backup-slide data-menu-title="B: Power curves" data-footer-part="Backup - Part II"}

<img src="../figures/prelim2_b14.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:695px!important;object-fit:contain" alt="Estimated power by number of participating colleges and spillover regime">

::: {.notes}
- **Question: How does power change with the number of colleges?** Under control only spillover, gains in power are small beyond about 40 colleges, since almost every control in those larger participant sets has a treated neighbor, which leaves little variation to separate treatment from spillover. For Checkerboard at a treatment effect of 1.5, with ρ = 0.5, ψ = 0.8β and random volunteering, power averaged 64.7 percent with 29 colleges and 33.9 percent with 58. The simulations draw participant sets separately at each size, which means estimated power can fall between adjacent points. The plot reports simulations at the displayed effect sizes, averaged across planning years.

<!-- II-B14 -->
:::

## Backup &middot; Spreading 25 treated colleges apart increased direct-effect error {.backup-slide data-menu-title="B: Fixed-budget layouts" data-footer-part="Backup - Part II"}

<img src="../figures/fixed_budget_maps.png" style="display:block;margin:0 auto;width:auto!important;height:auto!important;max-width:100%;max-height:215px!important;object-fit:contain" alt="Example allocations of 25 treated North Carolina colleges under five layouts">

<img src="../figures/fixed_budget_layout.png" style="display:block;margin:0.2em auto 0;width:auto!important;height:auto!important;max-width:100%;max-height:520px!important;object-fit:contain" alt="Direct-effect mean squared error relative to simple random sampling for seven layouts of 25 treated North Carolina colleges, by spillover regime and spatial dependence">

<p class="fig-note">Maps show one sampled allocation per layout. 58 North Carolina colleges, 500 allocations per layout with 40 outcomes each, treatment effect 1, spillover 0.8. Bars are 95% Monte Carlo intervals.</p>

::: {.notes}
- **Question: If the treatment budget is small, should treated colleges be spread apart or grouped?** Spreading them apart did worst. With 25 treated colleges, spread-apart layouts had 2.65 and 2.58 times the direct-effect MSE of SRS at ρ = 0 and 0.5 under control only spillover, and about 2.4 times under both arms, because controls near zero exposure were scarce and exposure varied less among controls.

- **Question: Is grouping the treated colleges better?** Grouping depended on the regime. Under control only, one block had 0.64 times SRS's MSE at ρ = 0 and 0.90 at ρ = 0.5, but under both arms it had about 2.0 times, because treatment and exposure became strongly correlated.

- **Question: What is the safe choice, and does the budget matter?** The two saturation designs were the safe choice: 0.78 to 0.89 times SRS under control only and within about 5 percent of SRS under both arms. With 15 treated colleges, spread apart, quadrants and several blocks stayed within about 10 percent of SRS under control only, while one block was 26 to 27 percent worse at ρ = 0.5. This is a quick experiment on one North Carolina map with pooled incidence ranks, and is not part of the main simulation study.

<!-- Results: results/fixed_budget_layout/summary.csv on branch exp/fixed-budget-layout; figure from tools/make_fixed_budget_figure.R. -->
:::

## Backup &middot; A one-SD college effect is about 0.3 SD per professional {.backup-slide data-menu-title="B: College effects" data-footer-part="Backup - Part II"}

$$d=\beta\sqrt{\operatorname{ICC}+(1-\operatorname{ICC})/m}$$

| Professionals per college | Power with 29 colleges | Power with 58 colleges |
|:---|---:|---:|
| 10 | 0.51 | 0.82 |
| 25 | 0.71 | 0.96 |
| 50 | 0.80 | 0.98 |

<p class="fig-note">SRS, both arms, individual effect 0.3 SD, ICC 0.05. Adjusted t test.</p>

::: {.notes}
- **Question: What does a treatment effect of one college-level standard deviation mean per professional?** With 25 professionals per college and an intraclass correlation of 0.05, a college-level effect of one standard deviation corresponds to about 0.3 standard deviations per professional, since d equals β times the square root of the ICC plus (1 − ICC) divided by the number of professionals. At an individual effect of 0.3, SRS under both arms has 0.71 power with 29 colleges and 0.96 with 58 when each college trains 25 professionals.

- **Question: How many professionals per college are needed?** With 29 colleges, power is 0.51, 0.71 and 0.80 for 10, 25 and 50 professionals, and with 58 colleges it is 0.82, 0.96 and 0.98.

<!-- translate -->
:::

## Backup &middot; Questions for the trial team {.backup-slide data-menu-title="B: Trial questions" data-footer-part="Backup - Part II"}

<ol class="asks" style="font-size: 1.0em; margin-top: 0.6em;">
<li><strong>How does the program spread?</strong> Mainly to untreated colleges nearby, or to every college, treated ones included? Is a shared border the right idea of "neighbor"?</li>
<li><strong>What is the education outcome</strong>, when would it be measured, and what improvement would be worth detecting?</li>
<li><strong>How many colleges and professionals?</strong> How many colleges would join (and would higher-incidence ones be more willing to join), how many professionals each would train, and would control colleges accept a delayed start?</li>
<li><strong>Target rates or deaths?</strong> Should allocation favor high-rate areas or the areas where most deaths occur?</li>
<li><strong>Who is trained, and who is assessed?</strong> Students and staff in workforce-development and disaster-response programs, EMS or other healthcare trainees? And in control colleges, who is measured?</li>
</ol>

::: {.notes}
- **Question: What do we need from the trial team?** The five questions on the slide: how the program spreads (and whether a shared border is the right idea of neighbor), what the education outcome is and what improvement is worth detecting, how many colleges and professionals would join, whether to target rates or deaths, and who is trained and who is assessed. Their answers set the spillover regime, the participation level and the trial inputs that decide which result applies.

<!-- questions -->
:::
