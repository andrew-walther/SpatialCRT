---
pagetitle: "Spatial Cluster Randomized Trials: Sampling Design with Spillover Effects & Spatial Dependence"
author: Andrew Walther
format:
  revealjs:
    theme: [simple, ../theme/unc-gillings.css, ../theme/prelim-overrides.css, ../standalone/theme/deck.css]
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



## {.section-divider data-background-color="#13294B" data-menu-title="Part I" data-footer-part="Part I"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Part I</span>
Spatial CRT - Spillover
<span class="divider-sub">Spillover and spatial dependence in cluster randomized trials</span>
</div>
:::

::: {.notes}
[0.25 min | running 0.25]

- Part I starts with why trials assign whole areas, then compares two ways to choose which areas get the intervention.
:::

## Trials of community programs assign whole areas to a treatment {#trials-of-community-programs-assign-whole-areas data-menu-title="Cluster randomization" data-footer-part="Part I - Background"}

::: {.columns style="align-items: center;"}
::: {.column width="48%"}
<img class="fig-full" src="../figures/fig_places.png" alt="Nine areas and their treated neighbors" style="max-height: 780px;">
:::
::: {.column width="50%"}
::: {.card .navy}
<h3>Cluster randomized trial (CRT)</h3>

Whole areas are randomized to intervention or control. Outcomes can still be measured for individuals.
:::

::: {.card style="margin-top: 0.8em;"}
<h3>Why clusters</h3>

The program is delivered to an area. Individual assignments could mix the intervention and usual practice.
:::
:::
:::

::: {.notes}
[1.25 min | running 1.5]

- Consider a program that trains probation officers in new procedures. One district can adopt the program while a neighboring district maintains its current practices. In this example, the district, not the person, is the unit we assign to treatment, although we still measure outcomes for the people each district serves. A trial that assigns whole groups this way is a cluster randomized trial, or CRT. Assigning individuals would mix the intervention and usual practice among officers in the same district.

- On the map, the dark areas receive the intervention and the light areas are controls. The arrows show how the program could reach across arms: an officer might share a new practice with a colleague in the next district, or one treatment provider might serve people from both. Randomizing districts lets us compare the two arms, but a control district that borders a treated district is exposed to the program, and its outcomes can then depend on which of its neighbors were treated. The design and the analysis both need to separate the program's own effect from the effect of being next to a treated district.

-----

- **Question: Why not randomize individuals?** The intervention is delivered to a district, and individual assignment would mix treated and untreated officers in one place, which pulls the estimated effect toward the null.

- **Question: What about correlation among people within a district?** It is quantified by the intracluster correlation coefficient, and ignoring it gives standard errors that are too small. This project models spatial dependence among clusters instead. Cluster-level random effects are listed as future work on the Limitations slide.

<!-- Source: Chapter 2 lines 106–124 and 214–241. -->
:::

## Neighboring outcomes can be similar for two reasons {data-menu-title="Spillover and dependence" data-footer-part="Part I - Background"}

<img class="fig-full" src="../figures/fig_background_mechanisms.png" alt="Diagrams of spillover and spatial dependence" style="max-height: 440px;">

::: {.cards .two}
::: {.card}
<h3>Spillover ($\psi$)</h3>

- Bed-net protection and school deworming extended beyond treated clusters <span class="cite">(Binka et al., 1998; Miguel and Kremer, 2004)</span>
- $\psi$ measures spillover from treated neighbors
:::
::: {.card .navy}
<h3>Spatial dependence ($\rho$)</h3>

- Neighboring areas can share providers, courts, labor markets, etc. <span class="cite">(Tobler, 1970)</span>
- $\rho$ measures spatial dependence among neighboring observations
:::
:::

::: {.notes}
[1.5 min | running 3]

- Nearby outcomes can look alike for two reasons, one in each panel. In the spillover panel, the dark center cluster is treated and the amber neighbors are the clusters whose outcomes can change as a result. In our model, ψ is the added effect on a cluster with a treated neighbor.

- Spillover has been observed. In northern Ghana, children in compounds without treated bed nets had lower mortality when they lived closer to compounds with treated nets. In western Kenya, untreated children who lived near schools in a deworming program had better health and attendance. Spillover into controls shrinks the gap between the arms, which makes the intervention look less effective than it is.

- The spatial dependence panel has no treatment. The shading shows outcomes that are similar among neighbors for other reasons, such as shared courts, treatment providers and labor markets. This follows Tobler's first law: nearby observations tend to be more related than distant ones.

- Spillover is the effect of a neighbor's treatment on a cluster's outcome. Spatial dependence links neighboring outcomes with or without treatment. In our model, ρ measures how strongly a cluster's outcome follows its neighbors' outcomes. Ignoring it treats the clusters as independent and biases the standard errors.

-----

- **Question: Can ψ and ρ be told apart?** ψ attaches to a cluster's own exposure to treated neighbors, and ρ attaches to the outcomes of its neighbors. The model estimates both, and the assignment rule determines how much exposure variation the data contain to estimate ψ.

<!-- Chapter 2 lines 127–149. Binka et al., PMID 9684633. -->
:::

## Spatial CRT analysis methods exist, but guidance is lacking for treatment allocation {#analysis-methods-exist-but-guidance-on-which-areas-to-treat-is-thin data-menu-title="Design gap" data-footer-part="Part I - Background"}

::: {.columns style="gap: 1.2em; font-size: 1.1em; margin-top: 0.6em;"}
::: {.column width="50%"}
### After the trial (analysis)

::: {.card}
13 trials in 10 papers used spatial analysis methods, usually as a supplementary analysis <span class="cite">(Jarvis et al., 2017)</span>
:::

- Spatial variables: distance to or density of treated neighbors <span class="cite">(Binka et al., 1998; Chao et al., 2015)</span>
- Spatial models: random effects built from spatial weights <span class="cite">(Silcocks, 2010)</span>
:::
::: {.column width="50%"}
### Before the trial (design)

::: {.card .navy}
The same review excluded trials that handled spatial effects only by design, such as buffer zones or separated clusters <span class="cite">(Jarvis et al., 2017)</span>
:::

- Choose which areas may receive treatment together
- Check that the assignment gives enough variation in exposure
:::
:::

<div class="take-home" style="margin-top: 1.4em;">We compare two assignment rules under spillover and spatial dependence conditions.</div>

::: {.notes}
[1.25 min | running 4.25]

- A 2017 systematic review by Jarvis and colleagues found 13 cluster randomized trials, in 10 papers, that used spatial methods, and in most of them the spatial analysis was supplementary.

- Spatial variables add a measure of nearby treatment to a regression, such as distance to treated households. In a typhoid vaccine trial, Chao and colleagues summed the risk of people living within 100 meters. Spatial models put geographic structure into the random effects, as Silcocks and colleagues did with multiple-membership random effects. In both examples, accounting for location changed the estimated intervention effect.

- We found little published guidance on design-stage assignment. The review excluded trials that used only design strategies such as buffer zones and therefore does not tell us how widely they are used or how well they work. The realized assignment also limits which comparisons between exposed and unexposed clusters an analysis can use.

- Our contribution is on the design side. We compare two assignment rules with the same outcome model and simulation settings.

-----

- **Question: How do buffer zones fit in?** A buffer zone drops exposed controls from the analysis, which removes the exposure variation needed to estimate spillover. They are listed as future work, and a backup slide shows the exposure problem.

- **Question: Did the review find that design-stage methods fail?** No. It excluded design-only trials and says nothing about how well they work.

- **Question: How does Watson and Smith (2025) relate to this work?** They treat treatment as a continuous dose based on distance to the nearest intervention site and estimate a dose-response function, instead of a discrete cluster-level intervention effect and spillover effect. Our model keeps the two discrete effects, β and ψ, and compares assignment rules.

<!-- Jarvis et al. 2017, doi:10.1186/s12982-017-0066-2 (abstract: ten papers, thirteen trials; spatial analysis usually supplementary). Chao et al. 2015, doi:10.1017/S0950268815000692 (abstract: potential exposure within 100 m). Literature review lines 364–399. -->

:::

## Proposed probation studies in North Carolina assign counties and larger districts to an intervention {#two-proposed-north-carolina-probation-trials-would-assign-districts-and-counties data-menu-title="Probation trials" data-footer-part="Part I - Background"}

::: {.columns style="gap: 1.2em; align-items: flex-start;"}
::: {.column width="50%"}
::: {.card}
<h3>Trauma-informed supervision</h3>

Counties in NC compose judicial districts which make up judicial divisions.
:::

<img class="fig-full" src="../figures/fig_nc_dcs_districts_half.png" alt="North Carolina judicial districts grouped by division" style="max-height: 560px; margin-top: 0.4em;">
:::
::: {.column width="50%"}
::: {.card .navy}
<h3>Specialty mental health probation</h3>

Cross-training and joint team meetings. Assign counties within managed care areas.
:::

<img class="fig-full" src="../figures/fig_nc_mco_half.png" alt="North Carolina counties grouped in four managed care areas" style="max-height: 560px; margin-top: 0.4em;">
:::
:::

::: {.notes}
[1.5 min | running 5.75]

- Two probation studies have been proposed in North Carolina, and each assigns whole areas to an intervention. Counties make up numbered judicial districts, and the districts are grouped into four judicial divisions, shown by color on the left map.

- The first study would test a trauma-informed supervision program. Officers who manage specialty caseloads would receive intensive training and follow-up sessions. Randomizing individual officers is not feasible, because officers in one county office are likely to affect each other, and the study would therefore assign districts, within divisions.

- The second study would test a strategy to improve specialty mental health probation, with cross-training and joint team meetings for probation officers and behavioral health providers. On the right map, the colors are the four managed care areas, and counties would be assigned within each area. Providers and managers can span several counties, so an intervention can be carried into a neighboring control county, and neighbors share providers and local conditions that make their outcomes similar.

- Both studies pose the same design question at different geographic scales: which areas should receive the intervention? We study it on small grids first, where every balanced allocation can be examined, and return to the district map after the simulation results.

-----

- **Question: Why districts rather than counties in the first study?** Randomizing officers is not feasible, and agency logistics favor larger units. Earlier plans for a similar study also used districts to limit spillover.

- **Question: Why assign within divisions or managed care areas?** Assigning within these regions keeps treated units from concentrating in one part of the state and controls for region-level policies and provider networks.

<!-- Chapter 2 lines 922–994. -->
:::

## Two cluster treatment allocation methods are the focus of this study {#we-compare-two-ways-to-choose-the-treated-areas data-menu-title="Research question" data-footer-part="Part I - Methods"}

<div class="take-home" style="margin-top: 0.8em; font-size: 1.3em; padding: 0.8em 1em;"><strong>Research question</strong><br/>How does the treatment assignment rule affect estimation error when spillover and spatial dependence are present?</div>

::: {.cards .three style="margin-top: 0.9em; font-size: 1.1em; gap: 0.9em;"}
::: {.card}
<h3>Simple random sampling (SRS)</h3>

Randomly assign half of the clusters to treatment. Every balanced allocation is equally likely.
:::
::: {.card .navy}
<h3>Block stratified sampling (BSS)</h3>

Randomly choose among balanced allocations in which no treated cluster borders another treated cluster.
:::
::: {.card .amber}
<h3>Conditions compared</h3>

- Spillover effect ($\psi$)
- Spatial dependence ($\rho$)
- Spillover mechanism (control only or both arms)
:::
:::

<p class="fig-note" style="font-size: 1.1em; margin-top: 0.5em;">Error measure: mean squared error (MSE) of the estimated treatment effect.</p>

::: {.notes}
[1 min | running 6.75]

- Our research question for Part I is "how does the treatment assignment rule affect estimation error when spillover and spatial dependence are present?" We compare two rules for choosing which clusters receive the intervention.

- Simple random sampling, or SRS, randomly picks a balanced allocation, with half of the clusters treated and half control. Every balanced allocation is equally likely. Block stratified sampling, or BSS, picks at random from only those balanced allocations in which no treated cluster borders another treated cluster, which keeps treated areas apart.

- Three conditions can change which rule does better: the size of the spillover effect, the strength of spatial dependence, and the spillover mechanism, meaning which clusters the spillover can reach.

- We measure error by the mean squared error of the intervention estimate. We also look at individual allocations, because a rule with low average error can still allow a few allocations with large error, and a trial uses only one allocation.

-----

- **Question: Why compare only SRS and BSS?** SRS is the standard baseline, and BSS is the simplest restriction that keeps treated clusters apart. Other allocation rules are not compared here.

- **Question: Why mean squared error?** The average of the per-allocation MSE equals the average squared bias plus the average variance, and the simulations report bias and variance as well. The backup slide on 2×4 results shows both.

:::

## Neighboring clusters are classified by levels of proximity {#neighbors-can-share-an-edge-a-corner-or-a-distance-band data-menu-title="Neighbor definitions" data-footer-part="Part I - Methods"}

<img class="fig-full" src="../figures/standalone_neighbors.png" alt="Rook, queen and distance-based neighbors of a reference cluster" style="max-height: 640px;">

<div class="callout-center" style="font-size: 1.15em; font-weight: 600;">The simulations use Rook (edge) neighbors</div>

::: {.notes}
[0.75 min | running 7.5]

- Before we can define exposure, we have to decide which clusters count as neighbors. In each panel the navy cluster is the reference, and the amber clusters are its neighbors under that panel's rule.

- Rook neighbors share an edge with the reference cluster. Queen neighbors also include clusters that touch only at a corner. Distance-based neighbors are all clusters whose centers fall within a set radius, which means they can include clusters that share neither an edge nor a corner.

- All of the grid simulations in Part I use rook neighbors.

-----

- **Note: why rook.** A treated cluster directly exposes a control through a shared edge, which makes exposures easy to count on a grid, and the same rook neighbors determine which outcomes enter the model's neighbor-outcome term. In a real trial, the neighbor definition would have to reflect how officers, courts and providers actually interact. Part II uses queen neighbors.

- **Question: Would queen or distance-based neighbors change the results?** Part I did not simulate them, and other neighbor structures are listed as future work. Part II uses queen neighbors as its primary definition and rook as a sensitivity analysis.

<!-- Chapter 2 lines 243–270. -->
:::

## The spillover mechanism determines which clusters are affected {#spillover-can-reach-controls-only-or-both-arms data-menu-title="Spillover mechanisms" data-footer-part="Part I - Methods"}

<img class="fig-full" src="../figures/standalone_spillover_regimes.png" alt="Binary exposure under the two spillover mechanisms" style="max-height: 620px;">

<div class="callout-center" style="font-size: 1.1em; font-weight: 600;">For binary exposure, any treated neighbor sharing an edge is enough for spillover exposure</div>

::: {.notes}
[1.25 min | running 8.75]

- Spillover can reach clusters in two ways. Both panels use the same assignment of treatment, with navy for treated clusters and gray for controls, and an amber circle marks a cluster that is exposed to spillover.

- Under the control-only mechanism, only controls can be exposed. Three of the control clusters share an edge with a treated cluster, and each has a circle. The control in the bottom row, third from the left, has no treated neighbor and is unexposed. No treated cluster can be exposed.

- Under the both-arms mechanism, the same three controls are exposed, and so are the three treated clusters that touch another treated cluster. The treated cluster at the top right has no treated neighbor and stays unexposed. Only the exposure rule changed between the panels, not the assignment.

- Exposure in Part I is binary: one treated neighbor is enough, and a second treated neighbor adds nothing. With the number of treated clusters fixed, the assignment determines which clusters are exposed, and so how much exposure varies. Part II lets exposure grow with the share of treated neighbors.

-----

- **Question: Why binary exposure?** It is the simplest definition and makes exposures easy to count. It is listed as a limitation, and additive and distance-decay exposure are future work.

- **Question: Which mechanism is realistic for a probation trial?** It depends on the intervention, and the take-home slide recommends deciding how spillover is expected to propagate before choosing an assignment rule.

:::

## Block stratified sampling isolates treated clusters from each other {#block-stratified-sampling-keeps-treated-clusters-apart data-menu-title="Assignment rules" data-footer-part="Part I - Methods"}

::: {.columns style="align-items: center; gap: 1.5em;"}
::: {.column width="60%"}
<img class="fig-full" src="../figures/fig_designs_grid_by_rule.png" alt="Block stratified and random example allocations on the 2×4, 3×3 and 3×4 grids" style="max-height: 830px;">
:::
::: {.column width="38%"}

<table class='alloc-table'><thead><tr><th>Grid Dimension</th><th>SRS allocations</th><th>BSS allocations</th></tr></thead><tbody> <tr><td>2×4</td><td>70</td><td>2</td></tr><tr><td>3×3</td><td>126</td><td>6</td></tr><tr><td>3×4</td><td>924</td><td>2</td></tr> </tbody></table>

<div class="card" style="margin-top: 0.9em; font-size: 0.78em;">
The number of allocations is $\binom{N}{\lfloor N/2 \rfloor}$ for $N$ clusters. BSS assignments are the allocations in which no treated cluster is adjacent to another treated cluster.
</div>
:::
:::

::: {.notes}
[1.25 min | running 10]

- The figure shows one example of each rule on each grid. Block stratified sampling, on the left, gives a checkerboard: treatment and control alternate across every shared edge. The name refers to blocking treated and control clusters together in this pattern. The random draw on the right happens to put several treated clusters next to each other. Simple random sampling can also produce a checkerboard, but only as one of many allocations.

- Each grid treats half of the clusters (rounded down) such that the number of balanced allocations is N choose floor of N over 2: 70 on the 2×4 grid, 126 on the 3×3 grid and 924 on the 3×4 grid. Block stratified sampling keeps only the allocations in which no treated cluster is adjacent to another, which leaves 2, 6 and 2.

- Under simple random sampling every balanced allocation is equally likely, and block stratified sampling draws uniformly from the smaller set. We draw one allocation for the whole grid, not each cluster separately.

-----

- **Question: Why only two BSS allocations on the 2×4 and 3×4 grids?** With rook neighbors and an even number of clusters, the only ways to treat half of them with no two treated clusters adjacent are the two checkerboard colorings.

- **Question: What inference is used when BSS has so few allocations?** With only 2 to 6 BSS allocations, the reference distribution for a randomization test is coarse (backup slide on randomization tests). The analysis conditions on the realized allocation and uses the spatial lag likelihood, and the simulations assess point estimation only. Interval coverage would need a separate study.

- **Question: Does BSS ever give the same allocation twice?** With only 2 to 6 allocations, a given allocation is repeated often. A backup slide shows that this limits randomization tests.

<!-- Chapter 2 lines 353–440 and 600–606. Counts read from presentation loader; SRS counts checked against choose(N, floor(N/2)). -->
:::

## The Spatial Autoregressive (SAR) lag model estimates the intervention effect {#the-spatial-lag-model-includes-treatment-spillover-and-dependence data-menu-title="Outcome model" data-footer-part="Part I - Methods"}

::: {style="font-size: 0.82em;"}
$$
y_i=\underbrace{\alpha}_{\text{intercept}}+
\underbrace{\beta x_i}_{\text{treatment}}+
\underbrace{\psi z_i}_{\text{spillover}}+
\underbrace{\rho\sum_{j\in\mathcal N(i)}w_{ij}y_j}_{\text{weighted neighbor outcomes}}+
\underbrace{\varepsilon_i}_{\text{error}},
\qquad \varepsilon_i \overset{\text{iid}}{\sim} \mathrm N(0,\sigma^2)
$$
:::

::: {.cards .two style="margin-top: 0.6em;"}
::: {.card}
<h3>Intervention effect</h3>

$\beta$ is the treatment effect, the effect we want to estimate. $x_i = 1$ if cluster $i$ is treated.
:::
::: {.card .navy}
<h3>Spillover effect</h3>

$\psi$ is an added effect for clusters neighboring other treated clusters, where $z_i = 1$ if cluster $i$ is exposed to spillover.
:::
::: {.card}
<h3>Spatial dependence</h3>

$\rho$ scales the average outcomes in rook-neighbor regions in the fitted model.
:::
::: {.card .amber}
<h3>Neighbor weights</h3>

$w_{ij}$ weights neighbor $j$'s outcome for cluster $i$. In the fitted model, $w_{ij} = 1/|\mathcal N(i)|$ for each rook neighbor and 0 otherwise.
:::
:::

::: {.notes}
[1.25 min | running 11.25]

- This is the spatial autoregressive, or SAR, model we use to generate outcomes and, with row-standardized weights, to analyze them. α is the intercept. The indicator x marks whether a cluster is treated, and β is the intervention effect, the quantity we want to estimate. The indicator z marks exposure to spillover, meaning the cluster has at least one treated neighbor under the mechanism in use, and ψ is the added effect for an exposed cluster.

- The ρ term links a cluster's outcome to its neighbors' outcomes. In the fitted model the weight is one over the number of rook neighbors for each neighbor of the cluster and zero otherwise, which means ρ multiplies the average outcome among a cluster's rook neighbors. A change in one cluster's outcome spreads to its neighbors, and from them onward. The errors are independent and normal with mean zero and variance σ².

- If z can be written in terms of x and the intercept, the model cannot separate β from ψ. The assignment rule determines whether that happens.

-----

- **Note: weight scales.** The simulations generate outcomes with binary weights, 1 for each neighbor with no averaging, and the fit row-standardizes them. On the fitted scale, a generating ρ of 0.01 is about 0.5, which is moderate spatial dependence.

- **Question: Is β the total effect of treating a cluster?** No. β and ψ are structural coefficients. With ρ not equal to 0, a change in one cluster's treatment spreads through the weights, so the marginal effect depends on β, ψ, ρ and the weights together. The simulations evaluate how well each design recovers β.

- **Question: Did the different weight scales produce the BSS advantage?** A small exploratory rerun with matching weights, at one spillover size, showed no BSS advantage in that setting. It did not reproduce the stored BSS error even with the original binary weights, which means it does not establish how much the weights explain. A fuller check is planned after the prelim.

:::

## Simulation shows how each assignment rule estimates the treatment effect {#we-simulate-every-balanced-assignment-on-three-small-grids .simulation-slide data-menu-title="Simulation procedure" data-footer-part="Part I - Methods"}

::::: {.sim-flow}
:::: {.sim-row}
::: {.sim-node}
<h3>Choose a scenario</h3>

Grid, spillover mechanism, $\psi$ and $\rho$
:::

<div class="sim-arrow" aria-hidden="true">→</div>

::: {.sim-node}
<h3>Enumerate balanced allocations</h3>

Mark the block-stratified subset.

<div class="sim-maps" role="img" aria-label="Two balanced 2 by 4 allocations. Dark cells are treated. The outlined checkerboard belongs to the block-stratified subset.">
  <div class="sim-map" aria-hidden="true"><i class="treated"></i><i class="treated"></i><i></i><i></i><i class="treated"></i><i></i><i class="treated"></i><i></i></div>
  <div class="sim-map sim-bss" aria-hidden="true"><i class="treated"></i><i></i><i class="treated"></i><i></i><i></i><i class="treated"></i><i></i><i class="treated"></i></div>
</div>
:::
::::

:::: {.sim-loop}
<h3>For each balanced allocation <em>a</em></h3>

::: {.sim-row}
<div class="sim-replication">
<h4>For each replication <em>r</em></h4>
<div class="sim-node">
<p>Simulate outcomes and fit the spatial lag model</p>
<p>$Y_{a,r} \longrightarrow \widehat{\beta}_{a,r}$</p>
</div>
</div>

<div class="sim-arrow" aria-hidden="true">→</div>

<div class="sim-node">
<h4>Calculate error for the allocation</h4>
<p>$\widehat{\beta}_{a,1}, \ldots, \widehat{\beta}_{a,R} \longrightarrow \widehat{\mathrm{MSE}}_{a}$</p>
<p>Also compute bias and variance.</p>
</div>
:::
::::

<div class="sim-arrow" aria-hidden="true">↓</div>

::: {.sim-node}
<h3>Compare the assignment rules</h3>

Summarize MSE and bias for SRS (all balanced allocations) and BSS (the block-stratified subset).
:::
:::::

:::: {.cards .three .sim-callouts}
::: {.card}
<h3>Simulation parameters</h3>

- $\alpha$ (intercept) = 0.2
- $\beta$ (treatment effect) = 1.0
- $\psi$ (spillover effect) = 0.5, 0.6, 0.7, 0.8
- $\rho$ (spatial dependence) = 0 or 0.01
- $\sigma^2$ (error variance) = 0.01
:::

::: {.card .navy}
<h3>Replications per allocation</h3>

- 2×4 grid: 50
- 3×3 grid: 50
- 3×4 grid: 10

Fewer replications on the 3×4 grid limit compute time, since it has 924 allocations.
:::

::: {.card .sim-error}
<h3>Error Estimation</h3>

$$
\widehat{\mathrm{MSE}}_{a}
= \frac{1}{R}\,\sum\limits_{r=1}^{R}
  \left(\widehat{\beta}_{a,r}-\beta\right)^2
$$

$R$ is the number of replications for allocation $a$.
:::
::::

::: {.notes}
[1 min | running 12.25]

- This flowchart follows the simulation setup. We start by choosing a scenario, which includes the grid dimension, spillover mechanism, spillover effect, and spatial dependence value. We also enumerate the possible treatment allocations for both sampling designs.

- For each allocation, we run replications that generate outcomes from the spatial lag model, fit the model to the obtained outcomes and record the estimated treatment effect. We then compute the bias, variance, and mean squared error for each allocation over the specified replications.

- The values in the cards are the ones we vary or fix: ψ from 0.5 to 0.8, ρ of 0 or 0.01, and 50 replications per allocation on the 2×4 and 3×3 grids. The 3×4 grid has 924 allocations, and we used 10 there to limit compute time. Last, we average the allocation-level errors over all balanced allocations for SRS and over the allowed subset for BSS.

-----

- **Note: weight scale.** The generating ρ = 0.01 uses binary weights with no averaging, and the fit row-standardizes them. On the fitted scale, 0.01 is about 0.5, which is moderate dependence, so the "ρ = 0.01" label should not be read as near independence.

- **Question: Why exhaustive enumeration instead of sampling allocations?** The grids are small (70, 126 and 924 balanced allocations), so we can evaluate every allocation. SRS error is then the exact average over everything a trial could draw, with no Monte Carlo error from drawing allocations. Within an allocation, the error is Monte Carlo over 50 (or 10) replications.

- **Question: Why only 10 replications on the 3×4 grid?** There are 924 allocations, each needing its own replications and model fits, so 10 per allocation keeps compute manageable. Each allocation's MSE is noisier, but the SRS and BSS averages are taken over many allocations.

- **Question: Why MSE as the criterion?** The average of the per-allocation MSE equals the average squared bias plus the average variance, and it counts both the collinearity bias under control-only spillover and the variance. The backup slide on 2×4 results shows both.

<!-- Chapter 2 lines 580–723; saved grid settings and loader; error SD from code/UnifiedSpatialSim/02_simulation_core.R. -->
:::

## Block stratified sampling lowers average error under control-only spillover and spatial dependence {#bss-lowers-mean-error-with-control-only-spillover-and-dependence data-menu-title="Control-only results" data-footer-part="Part I - Simulation Results"}

<img class="fig-full" src="../figures/standalone_mse_controls.png" alt="Treatment MSE across SRS assignments and both design means, control-only spillover" style="max-height: 520px;">

<p class="fig-note">2×4 grid. Boxes show the SRS assignment distribution. ◆ BSS mean, × SRS mean. Panels use different vertical scales. The numbers below use ψ = 0.5.</p>

- With spatial dependence (ρ = 0.01): BSS 0.165, SRS 0.304.
- Without spatial dependence (ρ = 0): SRS 0.173, BSS 0.262.

<p class="fig-note">Without spatial dependence, 22 of 70 assignments leave a control unexposed (MSE up to 0.007). The other 48, including both BSS assignments, have MSE 0.24–0.27.</p>

::: {.notes}
[1.25 min | running 13.5]

- Here we present results for the 2×4 grid when spillover reaches control clusters only. The horizontal axis is the spillover effect ψ, and the vertical axis is the mean squared error of the estimated treatment effect. Each box shows the spread across SRS allocations, the navy diamond is the BSS mean and the cross is the SRS mean. The two panels use different vertical scales.

- In the left panel, with spatial dependence, the BSS mean is below the SRS mean at each ψ except the largest, where they nearly meet. At ψ = 0.5, the MSEs are 0.165 for BSS and 0.304 for SRS. The right panel has no spatial dependence, and there the SRS mean is lower, 0.173 against 0.262.

- We can explain the right panel by splitting the 70 allocations. 22 leave at least one control unexposed, and their errors are close to zero. The other 48 expose every control and have MSE between 0.24 and 0.27. Both BSS allocations are in that second group, and the checkerboard exposure slide shows why that pattern raises their error without spatial dependence.

-----

- **Question: Why is BSS worse without spatial dependence?** Both BSS allocations are checkerboards that expose every control, which makes the exposure indicator z equal one minus x. The model then cannot separate β from ψ, and β̂ is biased by about −ψ. At ψ = 0.5 the squared bias is about 0.25, which matches the 0.24–0.27 range.

- **Question: Is the left-panel gap just Monte Carlo noise?** Each allocation uses 50 replications, and the BSS mean averages only two allocations. The SRS mean averages 70, so the BSS number is the noisier of the two. The next slides show the individual allocations.

- **Question: What does ρ = 0.01 mean?** It is on the generating scale with binary weights. On the fitted row-standardized scale it is about 0.5, so "with spatial dependence" is moderate dependence.

<!-- Chapter 2 lines 724–754. Rook classification and saved per-assignment CSV joined by assignment index. -->
:::

## Random sampling has smaller average error when spillover affects both arms {#srs-lowers-mean-error-with-spillover-into-both-arms data-menu-title="Both-arms results" data-footer-part="Part I - Simulation Results"}

<img class="fig-full" src="../figures/standalone_mse_both.png" alt="Treatment MSE across SRS assignments and both design means, spillover into both arms" style="max-height: 620px;">

<p class="fig-note">2×4 grid. Boxes show the SRS assignment distribution. ◆ BSS mean, × SRS mean. Panels use different vertical scales. The numbers below use ψ = 0.5.</p>

- With spatial dependence (ρ = 0.01): SRS 0.095, BSS 0.165.
- Without spatial dependence (ρ = 0): SRS 0.008, BSS 0.262.


::: {.notes}
[1.25 min | running 14.75]

- This is the same 2×4 grid, and spillover now reaches both arms. The BSS means are the same as on the previous slide, because a checkerboard has the same exposure pattern under either mechanism. The SRS mean is lower than the BSS mean in both panels, and the same pattern holds across the spillover settings on this grid and on the two larger grids (backup slides on larger grids and on where BSS ranks).

- At ψ = 0.5, with spatial dependence, the MSEs are 0.095 for SRS and 0.165 for BSS. Without spatial dependence they are 0.008 for SRS and 0.262 for BSS. Some SRS allocations place two treated clusters next to each other, which adds exposure variation within the treated arm that a checkerboard does not have.

- The averages and the extremes give different impressions. In the dependence example the largest SRS error is 1.03, compared with 0.19 for BSS. SRS has the lower average even though it includes allocations with errors well above either checkerboard, so an individual trial could still draw a poor allocation.

-----

- **Question: Why does SRS do so well without spatial dependence?** Most SRS allocations leave variation in who is exposed, so z and x are not collinear, and β̂ is close to unbiased. The checkerboard removes that variation, and its error is about ψ².

- **Question: Does that mean BSS is a bad design?** Not by this measure alone. It has lower error under control-only spillover with dependence, and the 2×4 worst case there favors BSS. The two mechanisms favor different rules, which the guidance slide takes up.

- **Note: the two mechanisms.** Which mechanism applies in a given trial is not known in advance, so the choice of rule depends on the expected spillover mechanism.

<!-- Chapter 2 lines 724–754, 793–806 and 846–864. Saved assignment rank CSV. -->
:::

## BSS allocations ("checkerboards") expose every control cluster {#a-design-consideration-checkerboards-expose-every-control data-menu-title="Checkerboard exposure" data-footer-part="Part I - Simulation Results"}

<img class="fig-full" src="../figures/fig_collinearity_grid.png" alt="Checkerboard with every control exposed and an assignment with unexposed controls" style="max-height: 500px;">

::: {.card style="margin-top: 0.4em; font-size: 1.0em; line-height: 1.25;"}
- Every control borders a treated cluster, under either spillover mechanism.
- The treatment estimate then combines treatment and spillover (β − ψ).
- Without spatial dependence, the BSS bias was −0.463 at ψ = 0.5 on the 3×4 grid, close to −ψ.
- A trial that also needs a spillover estimate should keep some controls unexposed.
:::

<p class="fig-note">2×4 grid, z under control-only spillover. On 3×3, one of six BSS assignments exposes every control and five leave one unexposed.</p>

::: {.notes}
[1 min | running 15.75]

- Consider the figure on the left. Every control borders a treated cluster and no two treated clusters share an edge. Under either spillover mechanism every control is therefore exposed, and z equals one minus x. The model can then estimate only the combined coefficient β − ψ, not β and ψ separately.

- On the right, some controls border treated clusters and some do not. That variation in z lets the model estimate the spillover effect. Simple random sampling can produce either kind of pattern.

- In the simulations without spatial dependence, the checkerboard bias is −0.463 at ψ = 0.5 on the 3×4 grid, close to −ψ, and the squared bias accounts for most of the BSS error in the 2×4 example on the control-only results slide. A trial that also needs the spillover effect should keep some controls unexposed.

-----

- **Question: Is β − ψ exact or a simulation result?** The identification statement is exact under the structural model: with z = 1 − x, only the combination β − ψ is identified. The bias near −ψ in the fits is empirical, from the 3×4 simulations, and it is −0.463 rather than −ψ.

- **Question: Do all BSS allocations behave this way?** On the 2×4 and 3×4 grids both BSS allocations are checkerboards and expose every control. On 3×3 there are six BSS allocations, and in none of them do two treated clusters share an edge. One exposes every control. Of the other five, four treat the center and three corners and one treats all four corners, and each of these leaves one control unexposed. That variation in z is why the 3×3 grid behaves differently without spatial dependence (backup slide on 3×3 results).

- **Question: Why not add an unexposed control to the BSS design?** On 3×3 that already happens in five of the six allocations. On the 2×4 and 3×4 grids the only allocations with no adjacent treated pair are the two checkerboards, and leaving a control unexposed there would require some treated clusters to share an edge. Whether such a design performs better is the open design question in the guidance slide.

- **Question: With spatial dependence the checkerboard is still collinear, so why does BSS have the lower mean error?** The checkerboard still gives z = 1 − x. On the 2×4 grid at ψ = 0.5 with control-only spillover, the BSS mean bias is −0.349 and the SRS mean bias is −0.270, which means BSS is not the less biased design. The difference is in the spread of errors across allocations: the standard deviation of MSE across allocations is 0.029 for the two BSS allocations and 0.405 for the 70 SRS allocations, and the SRS mean is raised by its large-error allocations. Without dependence the BSS bias is −0.496. Why dependence reduces the checkerboard bias has not been established.

<!-- Chapter 2 lines 657–668, 863 and 1175–1206. The 3×4 example also matches the saved corrected summaries. -->
:::



## Under spatial dependence, BSS avoids the largest-error allocations in the 2×4 grid {#with-dependence-bss-avoided-the-largest-errors-on-the-2x4-grid data-menu-title="Largest errors" data-footer-part="Part I - Simulation Results"}

<img class="fig-full" src="../figures/prelim_risk_dependence.png" alt="Assignment errors under control-only spillover with spatial dependence, with the two largest-error allocations drawn as an inset" style="max-height: 640px;">

<p class="fig-note">2×4 grid, control-only spillover, ψ = 0.5, ρ = 0.01. Each point is one assignment. The dashed line is the SRS mean, 0.30. The inset shows two large outlier allocations. The horizontal axis uses a square-root scale.</p>

::: {.card .navy style="text-align: center; font-size: 1.15em; width: fit-content; margin: 0.6em auto 0; padding-left: 1.6em; padding-right: 1.6em;"}
Worst assignment MSE: <strong>0.19</strong> (BSS), <strong>2.39</strong> (SRS)
:::

::: {.notes}
[1 min | running 16.75]

- This slide shows every allocation eligible under SRS on the 2×4 grid, with control-only spillover, spatial dependence and ψ = 0.5. Each point is one allocation, placed by its mean squared error, and the dashed line is the SRS mean. The two diamonds are the BSS allocations, and both fall to the left of that mean.

- With SRS, a trial could draw any of these points. 39 of the 70 have a higher error than the worse BSS allocation, and the worst is 2.39, about 13 times larger. The two points at the far right are mirror images. Each treats one end half of the grid, as the inset shows.

- This pattern depends on spatial dependence. Without it, a checkerboard was among the largest-error SRS allocations.

-----

- **Question: What does the dashed line show?** It is the SRS mean, the average MSE over all 70 allocations, 0.30. The SRS median is 0.24 and the BSS mean is 0.17.

- **Question: Which allocations have lower error than BSS?** 28 of the 70 are below the lower BSS error of 0.14. Of these, 19 leave one control unexposed and 9 expose all four controls. Those 9 treat at most one of the four corner clusters (backup slide on the scatter allocations).

- **Question: Why do the allocations that expose every control sit in groups near 0.25, 0.50 and 0.75?** Among the 48 that expose every control, the groups follow the number of treated corner clusters, which are the four clusters in the outer two columns. With 0 or 1 treated, MSE is 0.01 to 0.11. With 2 treated, which includes both BSS allocations, it is 0.14 to 0.28. With 3 or 4 treated, it is 0.47 to 0.78. The ranges do not overlap, and the error in each is mostly bias. Why corner clusters matter has not been established.

- **Question: Isn't comparing the two maximums unfair, since SRS has more allocations?** Yes, a maximum over 70 allocations tends to be larger than one over 2. That is why the notes also count how many SRS allocations exceed the worse BSS allocation (39 of 70).

- **Question: What do the two largest-error allocations look like?** They are mirror images (inset and backup slide on the scatter allocations). The two largest errors (MSE 2.39 and 2.36) belong to the allocations that treat one contiguous half of the grid, clusters 1 to 4 or clusters 5 to 8, with all controls on the other half. Only 2 of the 4 controls are exposed in each. The next four largest errors are 0.70 to 0.78, and each of those allocations exposes all four controls.

- **Note: ρ.** The result is for ρ = 0.01 on the generating scale (about 0.5 fitted). The no-dependence case is on the control-only results slide, where BSS has the higher mean.

<!-- Chapter 2 lines 690–754; saved assignment ranks. -->
:::

## Block stratified sampling on the judicial district map attempts to isolate same-arm districts {#an-illustrative-district-assignment-uses-division-strata data-menu-title="District assignment" data-footer-part="Part I - Application"}

::: {.columns style="gap: 0.8em; align-items: center;"}
::: {.column width="67%"}
<img class="fig-full" src="../figures/standalone_nc_bss_map.png" alt="Illustrative assignment of North Carolina judicial districts stratified by division" style="max-height: 760px;">
:::
::: {.column width="31%" style="font-size: 0.68em; line-height: 1.22;"}
::: {.card}
<h3>Sampling allocation</h3>

Trauma-informed supervision assigns 31 judicial districts within 4 judicial divisions.
:::

::: {.card .navy style="margin-top: 0.5em;"}
<h3>Design implications on irregular map</h3>

Potential block stratified sampling allocation across the NC map of judicial districts. Same-arm districts cannot be perfectly isolated from each other.
:::

::: {.card .amber style="margin-top: 0.5em;"}
<h3>Study context</h3>

- **Intervention:** Intensive training for probation officers supervising specialty caseloads.
- **Need for design recommendation:** Officers cannot be randomized individually, so whole districts are assigned to a treatment.
- **Estimation consideration:** The assignment rule (and spillover mechanism) affect how well the intervention effect can be estimated.
:::
:::
:::

::: {.notes}
[1 min | running 17.75]

- Here we apply block stratified sampling to the proposed trauma-informed supervision trial. The intervention is a training program for probation officers who supervise specialty caseloads. Officers within an office work together, and we therefore assign whole districts rather than individual officers.

- The 31 judicial districts are grouped into 4 divisions, outlined in gold, and the divisions serve as the strata, meaning the assignment is made within each division and each division has both intervention and control districts. Navy districts are intervention and light blue districts are control. The map shows one possible block stratified allocation within the divisions.

- Unlike the grids, this map is irregular, so some districts in the same arm still share a border. The allocation limits those shared borders where possible, and it is a candidate pattern for discussing feasibility rather than a result.

-----

- **Question: Why stratify by division?** It keeps treated districts spread across the state, so the intervention effect is not confounded with a region.

- **Question: How many same-arm districts border each other on this map?** Of the 72 pairs of districts that share a border, 10 pairs are both intervention districts and 14 pairs are both control districts in this illustrated allocation. The count treats district 19A and 19B as separate units and uses the 2023 Census county boundaries (presentation/tools/nc_district_adjacency.R).

- **Question: Do the borders on this map capture the contacts that matter?** Possibly not. If a provider serves districts on both sides of a boundary, or officers share a court across divisions, the contact structure differs from the map. We would check the assignment against those relationships before choosing districts.

- **Question: What does the intervention involve?** Intensive training and follow-up for probation officers who supervise specialty caseloads.

- **Question: Could the agency implement this allocation?** Judicial divisions are administrative units, and the randomization has to respect how supervision is organized. We would first discuss with the agency which assignment patterns it can implement.

- **Note: district count.** There are 31 units: districts 1 to 30, with district 19 split into 19A and 19B on the map.

<!-- Source: Chapter 2 lines 922–1065. -->
:::

## The expected spillover mechanism should guide the assignment rule {#the-expected-spillover-mechanism-should-guide-the-assignment-rule data-menu-title="Take-home" data-footer-part="Part I - Discussion"}

<div class="take-home" style="margin: 0.2em 0 0.6em; font-size: 0.95em; padding: 0.3em 0.8em;"><strong>Key Consideration</strong><br/>How is spillover expected to propagate?</div>

::: {style="display: grid; grid-template-columns: 1fr 1fr; gap: 0.7em; align-items: stretch; font-size: 0.88em; line-height: 1.25;"}
::: {.card style="font-size: 1.1em; line-height: 1.3;"}
<h3>Control only</h3>

- Under spatial dependence, BSS had lower average error on all three grids.
- In the 2×4 grid, BSS avoided the largest single-allocation errors. Worst MSE at ψ = 0.5, generating ρ = 0.01: 2.39 SRS, 0.19 BSS.
- At ψ = 0.8, the means were nearly equal on the 2×4 and 3×4 grids.
- Without spatial dependence, the comparison varied by grid.
:::

::: {}
::: {.card .navy}
<h3>Both arms</h3>

- SRS had lower average estimation error in all settings considered.
:::

::: {.card .amber style="margin-top: 0.7em;"}
<h3>For the probation studies</h3>

- If spillover mainly reaches controls, consider BSS within divisions when shared courts and providers also make outcomes spatially dependent.
- If the study also needs a spillover estimate, check that exposure varies among controls. A checkerboard exposes every control.
:::
:::
:::

::: {.notes}
[1 min | running 18.75]

- The main consideration for choosing an assignment rule is how spillover is expected to propagate. When it reaches control clusters only and outcomes are spatially dependent, BSS had lower average error on all three grids (backup slides on larger grids and on where BSS ranks), and on the 2×4 grid it avoided the largest single-allocation errors: the worst MSE was 2.39 for SRS and 0.19 for BSS. At the largest spillover effect, the means were nearly equal on the 2×4 and 3×4 grids.

- When spillover reaches both arms, SRS had lower average error in all settings we considered, which makes SRS well suited to that case.

- For the probation studies, if spillover mainly reaches controls, we would consider BSS within the divisions, particularly where shared courts and providers also make outcomes dependent. If a study also needs a spillover estimate, we would check that exposure varies among controls, since a checkerboard exposes every control.

-----

- **Question: What if we don't know which mechanism applies?** On the 2×4 grid with dependence, BSS avoided the largest single-allocation errors under control-only spillover, and SRS had the lower mean when both arms were exposed. A trial team should state its expected mechanism, and the neighbor structure it assumes, before choosing the rule.

- **Question: What about no spatial dependence?** Without dependence under control-only spillover, the comparison varied by grid: BSS had the lower mean on 3×3 and SRS on 2×4 and 3×4.

- **Question: Do these results apply to the probation studies as they are?** They apply to the extent that the district map behaves like the grids. The map is irregular, so we would examine borders and shared courts and providers directly, as described on the previous slide.

<!-- Merges the former probation-guidance and take-home slides (source kept in reviews/2026-12-01-dropped-slides-20-21.md). Chapter 2 lines 997–1172. -->
:::

## Design guidance is limited by binary exposure setup and small study regions {#small-grids-and-binary-exposure-limit-the-guidance data-menu-title="Limitations and future work" data-footer-part="Part I - Discussion"}

::: {.columns style="font-size: 1.2em; margin-top: 0.6em;"}
::: {.column width="50%"}
### Limitations

- Small regions considered for simulation
- Only one neighbor structure considered for spatial dependence and spillover
- Binary exposure ignores potential accumulation across treated neighbors
- Spillover (ψ) and spatial dependence (ρ) considered on limited values
- Checkerboards expose every control cluster
:::
::: {.column width="50%"}
### Future work

- Study additive and distance-decay exposure; other neighbor structures
- Evaluate buffer-zone designs
- Test robustness to alternative spatial models
- Add cluster-level random effects (intracluster correlation)
- Compare rules on irregular maps and under unequal incidence
:::
:::

::: {.notes}
[1 min | running 19.75]

- A few limitations apply to these simulations. They cover small regular grids, with one neighbor structure for both spillover and spatial dependence and a binary exposure indicator. With binary exposure, once one neighbor is treated, a second treated neighbor adds nothing, but a real intervention might spread more strongly when several nearby districts are treated, or more weakly over longer distances. Spillover and spatial dependence were varied over a limited set of values, and checkerboards expose every control cluster.

- Future work includes exposure definitions that count treated neighbors or down-weight distant ones, other neighbor structures, buffer-zone designs and other spatial models. A cluster-level random effect for intracluster correlation is a natural later extension.

- Part II takes up several of these directions, including unequal incidence, proportional exposure, an irregular map and sensitivity analyses with other spatial models.

-----

- **Question: What is a buffer-zone design?** Exposed controls are left out of the main analysis, which removes the spillover from the treatment comparison at the cost of sample size.

- **Question: What does a cluster-level random effect add?** It would let individual-level outcomes carry intracluster correlation alongside the spatial terms.

- **Question: Why only a few values of ψ and ρ?** The grids were run at four ψ values and two ρ values to keep the number of allocations and replications manageable. On the fitted row-standardized scale, ρ = 0.01 is about 0.5.

- **Note: checkerboards expose every control.** This is a property of the design, covered on the checkerboard slide, and it limits what BSS can say about spillover.

<!-- Chapter 2 lines 1173–1348. -->
:::

<!-- PRELIM-BACKUP-START: Part I backup slides follow; the combined deck adds one divider before them. -->

## {.section-divider data-background-color="#13294B" data-menu-title="Backup - Part I" data-footer-part="Backup - Part I"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Backup &middot; Part I</span>
Spatial CRT - Spillover
<span class="divider-sub">Part I supporting methodology and results</span>
</div>
:::

::: {.notes}
The backup slides support questions that may come up in discussion. Each note begins with the question it answers. They are grouped by topic: model and weights, simulation results, design properties, and trial planning.
:::

## Backup &middot; Why use a spatial lag model? {.backup-slide data-menu-title="B: Spatial lag model" data-footer-part="Backup - Part I"}

- The spatial lag model propagates outcome responses through neighboring areas.
- A conditional autoregressive model can represent spatially correlated residuals.
- Bayesian spatial specifications add prior assumptions and propagate uncertainty through the fit.

::: {.notes}
- **Question: Why use a spatial lag model?** It puts the dependence mechanism in the outcome equation: a cluster's outcome responds to its neighbors' outcomes through ρ.

- A conditional autoregressive model instead represents spatially correlated residuals. Bayesian spatial specifications add prior assumptions and carry uncertainty through the fit.

<!-- Part I rehearsal question Q04. -->
:::

## Backup &middot; The spatial lag equation has an equilibrium form {.backup-slide data-menu-title="B: Equilibrium model" data-footer-part="Backup - Part I"}

$$
\mathbf y=(\mathbf I-\rho\mathbf W)^{-1}
(\alpha\mathbf 1+\mathbf x\beta+\mathbf z\psi+\boldsymbol\varepsilon)
$$

<p class="fig-note">$\mathbf x$ gives treatment assignments and $\mathbf z$ gives spillover exposure. The inverse propagates their effects over the neighbor graph.</p>

::: {.notes}
- **Question: How is the model written in equilibrium form?** Outcomes equal the inverse of I − ρW times the linear predictor and the errors, so each cluster's effect spreads across the neighbor graph through that spatial multiplier.

- For independent Gaussian errors, the log likelihood contains the log absolute determinant of I − ρW and the squared residual after transforming the outcomes by I − ρW. Given ρ, the remaining terms fit as a Gaussian regression.

<!-- Chapter 2, lines 1425–1465. -->
:::

## Backup &middot; Marginal contrasts depend on the change in the full assignment {.backup-slide data-menu-title="B: Marginal contrasts" data-footer-part="Backup - Part I"}

$$
\mathbb E[Y_i(0,\mathbf 1)]-\mathbb E[Y_i(0,\mathbf 0)]
$$

<p class="fig-note">$Y_i$ takes own assignment first and other clusters’ assignments second. $\mathbf 1$ means everyone else is treated and $\mathbf 0$ means everyone else is a control.</p>

::: {.notes}
- **Question: How is a marginal spillover contrast defined?** The focal cluster stays at control, and we compare the case where every other cluster is treated with the case where every other cluster is a control.

- Changing the other clusters' assignments changes the focal cluster's exposure. The contrast depends on β, ψ, ρ and W through the spatial multiplier.

<!-- Chapter 2, lines 507–525. -->
:::

## Backup &middot; Generation and fitting use different weight scales {.backup-slide data-menu-title="B: Weight scales" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_weight_matrices.png" alt="Generation and fitting use different weight scales" style="max-height: 690px;">

<p class="fig-note">2×4 grid, control only. Generating ρ = 0.01 on binary weights. Median fitted ρ̂ = 0.50 on the row-normalized scale.</p>

::: {.notes}
- **Question: Could the different weight scales explain the BSS advantage?** The generating model uses ρ = 0.01 on binary subject-level weights, and the fit row-standardizes them. In the 2×4 control-only example, the median of the assignment-level mean fitted coefficients is 0.50.

- The exploratory rerun with matching weights is summarized in the reserve answers on the Outcome model slide. A fuller check is planned after the prelim.

<!-- Chapter 2 lines 527–562; saved rho_mse results; review/notes/2026-10-28-rho-scale-note.md. -->
:::

## Backup &middot; Allocations behind the outliers on the control-only box plot {.backup-slide data-menu-title="B: Control-only outliers" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/fig_followup_outliers_control_only.png" alt="The eight SRS allocations beyond the whiskers of the control-only box plot at spillover 0.5" style="max-height: 640px;">

<p class="fig-note">2×4 grid, control only, ψ = 0.5, ρ = 0.01. Supports the slide "Block stratified sampling lowers average error under control-only spillover and spatial dependence". The eight allocations beyond the whiskers of the SRS box plot, ordered by MSE. Navy is intervention, amber is a control exposed to spillover, and gray is an unexposed control.</p>

::: {.notes}
- **Question: What are the outliers on the control-only box plot?** At ψ = 0.5 there are eight. The two largest, MSE 2.39 and 2.36, are mirror images that each treat one end half of the grid and expose only 2 of the 4 controls. Their error is almost all bias, with a mean estimate 1.53 and 1.51 too high. These two are the largest outliers at every ψ.

- The other six have MSE 0.56 to 0.78. Each exposes all four controls and treats three or four of the four corner clusters, and their bias runs from −0.88 to −0.74. Exposing fewer controls explains the two largest outliers only. Why a half-grid allocation biases the estimate upward has not been established.

<!-- Source: figures/followup_allocations.csv (tools/make_part1_followup_figures.R). Outliers use the boxplot.stats rule, as the box plot does. -->
:::

## Backup &middot; Allocations behind the outliers on the both-arms box plot {.backup-slide data-menu-title="B: Both-arms outliers" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/fig_followup_outliers_both_arms.png" alt="The four SRS allocations beyond the whiskers of the both-arms box plot at spillover 0.5" style="max-height: 420px;">

<p class="fig-note">2×4 grid, spillover into both arms, ψ = 0.5, ρ = 0.01. Supports the slide "Random sampling has smaller average error when spillover affects both arms". The four allocations beyond the whiskers of the SRS box plot, ordered by MSE. Navy is intervention and gray is control. An amber circle marks a cluster exposed to spillover, treated or control.</p>

::: {.notes}
- **Question: What are the outliers on the both-arms box plot?** At ψ = 0.5 with spatial dependence there are four. The two largest, MSE 1.03 and 1.01, are the same half-grid allocations as on the control-only plot. Each exposes 6 of the 8 clusters, and the error is mostly bias, about 1.00 too high in both.

- The third, MSE 0.50, treats the middle two columns and exposes all eight clusters, with bias 0.69. The fourth is a BSS allocation, MSE 0.19 and bias −0.38. Most SRS allocations have small error in this setting, with a median of 0.06, which is why the BSS allocation falls beyond the whiskers.

<!-- Source: figures/followup_allocations_both_arms.csv (tools/make_part1_followup_figures.R), from the saved TrtSpill results. -->
:::

## Backup &middot; Assignment-level error and bias on the 2×4 grid {.backup-slide data-menu-title="B: 2×4 results" data-footer-part="Backup - Part I"}

::: {.columns}
::: {.column width="50%"}
### Control only

`````{=html}
<table class="deck">
 <thead>
  <tr>
   <th style="text-align:right;"> ρ </th>
   <th style="text-align:right;"> ψ </th>
   <th style="text-align:right;"> SRS MSE </th>
   <th style="text-align:right;"> SD </th>
   <th style="text-align:right;"> Bias </th>
   <th style="text-align:right;"> BSS MSE </th>
   <th style="text-align:right;"> SD </th>
   <th style="text-align:right;"> Bias </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.5 </td>
   <td style="text-align:right;"> 0.304 </td>
   <td style="text-align:right;"> 0.405 </td>
   <td style="text-align:right;"> -0.270 </td>
   <td style="text-align:right;"> 0.165 </td>
   <td style="text-align:right;"> 0.029 </td>
   <td style="text-align:right;"> -0.349 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.6 </td>
   <td style="text-align:right;"> 0.382 </td>
   <td style="text-align:right;"> 0.406 </td>
   <td style="text-align:right;"> -0.342 </td>
   <td style="text-align:right;"> 0.269 </td>
   <td style="text-align:right;"> 0.046 </td>
   <td style="text-align:right;"> -0.471 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.7 </td>
   <td style="text-align:right;"> 0.471 </td>
   <td style="text-align:right;"> 0.414 </td>
   <td style="text-align:right;"> -0.414 </td>
   <td style="text-align:right;"> 0.404 </td>
   <td style="text-align:right;"> 0.065 </td>
   <td style="text-align:right;"> -0.594 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.8 </td>
   <td style="text-align:right;"> 0.573 </td>
   <td style="text-align:right;"> 0.439 </td>
   <td style="text-align:right;"> -0.486 </td>
   <td style="text-align:right;"> 0.569 </td>
   <td style="text-align:right;"> 0.087 </td>
   <td style="text-align:right;"> -0.716 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.5 </td>
   <td style="text-align:right;"> 0.173 </td>
   <td style="text-align:right;"> 0.117 </td>
   <td style="text-align:right;"> -0.343 </td>
   <td style="text-align:right;"> 0.262 </td>
   <td style="text-align:right;"> 0.009 </td>
   <td style="text-align:right;"> -0.496 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.6 </td>
   <td style="text-align:right;"> 0.248 </td>
   <td style="text-align:right;"> 0.168 </td>
   <td style="text-align:right;"> -0.411 </td>
   <td style="text-align:right;"> 0.366 </td>
   <td style="text-align:right;"> 0.010 </td>
   <td style="text-align:right;"> -0.597 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.7 </td>
   <td style="text-align:right;"> 0.338 </td>
   <td style="text-align:right;"> 0.229 </td>
   <td style="text-align:right;"> -0.480 </td>
   <td style="text-align:right;"> 0.492 </td>
   <td style="text-align:right;"> 0.010 </td>
   <td style="text-align:right;"> -0.697 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.8 </td>
   <td style="text-align:right;"> 0.441 </td>
   <td style="text-align:right;"> 0.299 </td>
   <td style="text-align:right;"> -0.548 </td>
   <td style="text-align:right;"> 0.639 </td>
   <td style="text-align:right;"> 0.008 </td>
   <td style="text-align:right;"> -0.798 </td>
  </tr>
</tbody>
</table>

`````
:::
::: {.column width="50%"}
### Both arms

`````{=html}
<table class="deck">
 <thead>
  <tr>
   <th style="text-align:right;"> ρ </th>
   <th style="text-align:right;"> ψ </th>
   <th style="text-align:right;"> SRS MSE </th>
   <th style="text-align:right;"> SD </th>
   <th style="text-align:right;"> Bias </th>
   <th style="text-align:right;"> BSS MSE </th>
   <th style="text-align:right;"> SD </th>
   <th style="text-align:right;"> Bias </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.5 </td>
   <td style="text-align:right;"> 0.095 </td>
   <td style="text-align:right;"> 0.176 </td>
   <td style="text-align:right;"> 0.031 </td>
   <td style="text-align:right;"> 0.165 </td>
   <td style="text-align:right;"> 0.029 </td>
   <td style="text-align:right;"> -0.349 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.6 </td>
   <td style="text-align:right;"> 0.115 </td>
   <td style="text-align:right;"> 0.208 </td>
   <td style="text-align:right;"> 0.030 </td>
   <td style="text-align:right;"> 0.269 </td>
   <td style="text-align:right;"> 0.046 </td>
   <td style="text-align:right;"> -0.471 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.7 </td>
   <td style="text-align:right;"> 0.138 </td>
   <td style="text-align:right;"> 0.242 </td>
   <td style="text-align:right;"> 0.029 </td>
   <td style="text-align:right;"> 0.404 </td>
   <td style="text-align:right;"> 0.065 </td>
   <td style="text-align:right;"> -0.594 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.01 </td>
   <td style="text-align:right;"> 0.8 </td>
   <td style="text-align:right;"> 0.162 </td>
   <td style="text-align:right;"> 0.279 </td>
   <td style="text-align:right;"> 0.027 </td>
   <td style="text-align:right;"> 0.569 </td>
   <td style="text-align:right;"> 0.087 </td>
   <td style="text-align:right;"> -0.716 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.5 </td>
   <td style="text-align:right;"> 0.008 </td>
   <td style="text-align:right;"> 0.044 </td>
   <td style="text-align:right;"> -0.014 </td>
   <td style="text-align:right;"> 0.262 </td>
   <td style="text-align:right;"> 0.009 </td>
   <td style="text-align:right;"> -0.496 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.6 </td>
   <td style="text-align:right;"> 0.011 </td>
   <td style="text-align:right;"> 0.061 </td>
   <td style="text-align:right;"> -0.017 </td>
   <td style="text-align:right;"> 0.366 </td>
   <td style="text-align:right;"> 0.010 </td>
   <td style="text-align:right;"> -0.597 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.7 </td>
   <td style="text-align:right;"> 0.015 </td>
   <td style="text-align:right;"> 0.082 </td>
   <td style="text-align:right;"> -0.020 </td>
   <td style="text-align:right;"> 0.492 </td>
   <td style="text-align:right;"> 0.010 </td>
   <td style="text-align:right;"> -0.697 </td>
  </tr>
  <tr>
   <td style="text-align:right;"> 0.00 </td>
   <td style="text-align:right;"> 0.8 </td>
   <td style="text-align:right;"> 0.019 </td>
   <td style="text-align:right;"> 0.107 </td>
   <td style="text-align:right;"> -0.023 </td>
   <td style="text-align:right;"> 0.639 </td>
   <td style="text-align:right;"> 0.008 </td>
   <td style="text-align:right;"> -0.798 </td>
  </tr>
</tbody>
</table>

`````
:::
:::

<p class="fig-note">SD is across assignments. The companion tables contain the 3×3 and 3×4 results.</p>

::: {.notes}
- **Question: How do I read the full error comparison?** Each row gives the mean assignment MSE, the standard deviation of MSE across assignments, and the mean fitted β bias, for one grid, spillover mechanism and parameter setting.

- Compare the two designs within the same mechanism, grid and parameter setting. The standard deviation describes how MSE varies across assignments.

<!-- Source: saved grid tables. -->
:::

## Backup &middot; Without spatial dependence, the 2×4 BSS assignments are among the worst {.backup-slide data-menu-title="B: No-dependence errors" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_risk_independent.png" alt="Assignment errors separated by control exposure without spatial dependence" style="max-height: 715px;">

<p class="fig-note">2×4, control only, ψ = 0.5 and ρ = 0. The dashed line is the SRS mean. Both rules include a worst assignment of MSE 0.268.</p>

::: {.notes}
- **Question: How do the largest errors change without spatial dependence?** Both BSS assignments expose all controls and lie in the higher-error group, and at least one of them has the largest observed SRS error.

<!-- Source: saved 2×4 assignment results. -->
:::

## Backup &middot; Collinear assignments carry bias of about −ψ {.backup-slide data-menu-title="B: Aliasing and bias" data-footer-part="Backup - Part I"}

In a checkerboard under either spillover mechanism, $z_i=1-x_i$ and the linear predictor identifies only $\alpha+\psi$ and $\beta-\psi$.

| Assignment pattern | Treatment bias in the simulation |
|---|---|
| Checkerboard under either mechanism, no spatial dependence | About $-\psi$, or 50–80% of $\beta$ in magnitude |
| Identifiable 2×4 both-arms comparison | About 1–3% of $\beta$ in magnitude |

::: {.notes}
- **Question: Why can't treatment and spillover be estimated separately in a checkerboard?** Under either mechanism, z equals one minus x, so the model identifies only α + ψ and β − ψ.

- In the simulated range, the treatment bias on a checkerboard without spatial dependence is about −ψ, which is 50% to 80% of β. For the identifiable 2×4 both-arms comparison, the bias is 1% to 3% of β.

<!-- Chapter 2 lines 1175–1206; Part I rehearsal questions Q08 and Q10. -->
:::

## Backup &middot; Allocations behind the points on the error scatter {.backup-slide data-menu-title="B: Scatter allocations" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/fig_followup_examples.png" alt="The two largest-error allocations, the two BSS allocations and the four smallest-error allocations" style="max-height: 640px;">

<p class="fig-note">2×4 grid, control only, ψ = 0.5, ρ = 0.01. Supports the slide "Under spatial dependence, BSS avoids the largest-error allocations in the 2×4 grid". Navy is intervention, amber is a control exposed to spillover, and gray is an unexposed control.</p>

::: {.notes}
- **Question: What are the two points at the far right of the scatter?** They are the two allocations in the top row, mirror images that each treat one end half of the grid (clusters 1 to 4 or 5 to 8). The two controls at the far end are unexposed, and the two exposed controls sit between them and the treated clusters. MSE is 2.39 and 2.36, and the error is almost all bias (the mean estimate is 1.53 and 1.51 too high).

- **Question: What do the smallest-error allocations look like?** The four on the bottom row have MSE 0.01 to 0.04. The first exposes all four controls and the other three leave one control unexposed. The two BSS allocations have MSE 0.14 and 0.19, and 28 of the 70 allocations are below the lower one.

<!-- Source: figures/followup_allocations.csv (tools/make_part1_followup_figures.R). -->
:::

## Backup &middot; BSS can outperform SRS under the control-only spillover mechanism with spatial dependence {.backup-slide data-menu-title="B: Where BSS ranks" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_bss_rank.png" alt="The position of BSS among SRS assignments varies by regime" style="max-height: 440px;">

::: {.card style="margin-top: 0.3em; font-size: 0.95em;"}
- Each point is one spillover strength on one grid, for ρ = 0 and ρ = 0.01.
- A point to the right of the dashed line means the BSS mean is below the median SRS error.
- Control only, with spatial dependence: 40% to 60% of SRS assignments have higher error than the BSS mean. Both arms: at most 29%.
:::

::: {.notes}
- **Question: How does BSS compare with individual SRS allocations on every grid?** The earlier slides compared averages. This plot compares the BSS mean with the individual SRS allocations. The horizontal axis is the percentage of SRS allocations with an error higher than the BSS mean, and there is one point for each spillover effect value on each grid, with the two dependence settings in separate rows. The dashed line at 50 percent marks where the BSS mean equals the median SRS error.

- Under control-only spillover with spatial dependence, the percentages run from 40 to 60, which puts the BSS mean in the middle of the SRS errors. BSS reaches that level while avoiding the largest-error allocations, and it has a lower mean error than SRS in these settings. In the row without spatial dependence the percentages run from 1 to 53. At ψ = 0.5 the SRS mean is lower than the BSS mean on the 2×4 grid (0.173 against 0.262) and on the 3×4 grid (0.133 against 0.226), and the BSS mean is lower on the 3×3 grid (0.042 against 0.114).

- Under both-arms spillover, SRS has the lower mean error, and the percentages stay below 30. When spillover is expected to reach both arms, simple random sampling is the better choice, and BSS is better suited to control-only spillover when outcomes are spatially dependent.


- **Question: Why compare to the median?** A mean can be pulled up by a few large-error allocations. On 2×4 at ψ = 0.5 with dependence, the SRS median is 0.24 and the SRS mean is 0.30, and the BSS mean is 0.17.

- **Question: Does the share change with ψ?** On the 3×4 grid it falls from 56% to 40% as ψ rises, so the BSS mean moves above the SRS median at the largest spillover effect. On 2×4 and 3×3 it stays at 57–60%.

- **Note: mean and median.** On the 3×4 grid without spatial dependence, 53% of SRS allocations have higher error than the BSS mean of 0.226, which puts the BSS mean below the SRS median, while the SRS mean of 0.133 is lower than the BSS mean. The SRS mean lies below the SRS median in that setting, and the two comparisons can point in different directions.

- **Note: other grids.** With spatial dependence and control-only spillover at ψ = 0.5, BSS also avoided the largest errors on the other two grids: worst MSE 0.50 for BSS against 1.20 for SRS on 3×3, and 0.18 against 2.57 on 3×4.

- **Note: what the plot shows.** It compares a design average with individual SRS draws. A BSS trial draws one of the BSS allocations, and the errors within each set are on the earlier slides.

<!-- Saved bss_rank_among_srs.csv and loader rank calculation. -->
:::

## Backup &middot; Findings are consistent across the larger grid settings {.backup-slide data-menu-title="B: Larger grids" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_mse_larger_grids.png" alt="Mean-error comparisons on larger grids" style="max-height: 590px;">

::: {.card style="margin-top: 0.2em; font-size: 0.88em; line-height: 1.25;"}
- With spatial dependence on the larger grids:
    - BSS has the lower mean error under control-only spillover
    - SRS has the lower mean error under both-arms spillover
- **Exception:** without spatial dependence and with control-only spillover, BSS is lower on 3×3 and SRS is lower on 3×4.
:::

::: {.notes}
- **Question: Do the results hold on the larger grids?** With spatial dependence, BSS has the lower mean error under control-only spillover on both larger grids, and SRS has the lower mean error when both arms are exposed.

- Without spatial dependence and with control-only spillover, the grids differ. On the 3×3 grid at ψ = 0.5, the BSS mean is 0.042 and the SRS mean is 0.114, because the odd grid allows near-checkerboards that leave an unexposed control. On the 3×4 grid every checkerboard exposes all controls, and the SRS mean is lower.

- To read the figure, the top row is control-only spillover and the bottom row is both arms. Columns separate the two grids and the dependence settings, with blue boxes for dependence and amber boxes for none. Boxes show the SRS distribution at each ψ and navy diamonds are BSS assignments. The vertical axis uses a square-root scale and differs by row, so compare diamonds with their own boxes.

<!-- Chapter 2 lines 793–907; saved assignment ranks. -->
:::

## Backup &middot; Without spatial dependence, 3×3 BSS has lower mean error under control-only spillover {.backup-slide data-menu-title="B: 3×3 results" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_mse_3x3.png" alt="Without dependence, 3×3 BSS has lower mean error under control-only spillover" style="max-height: 715px;">

::: {.notes}
- **Question: How does the odd grid affect BSS?** At ψ = 0.5, the BSS mean is 0.042 and the SRS mean is 0.114.

- One of the six 3×3 BSS assignments exposes every control and the other five leave at least one control unexposed. Every assignment follows the checkerboard rule for the odd grid.

<!-- Chapter 2, lines 407–422 and 793–806. -->
:::

## Backup &middot; On the 3×4 grid, spatial dependence changes the comparison {.backup-slide data-menu-title="B: 3×4 results" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/standalone_mse_3x4.png" alt="On the 3×4 grid, dependence changes the comparison" style="max-height: 715px;">

::: {.notes}
- **Question: How does the largest grid change the comparison?** Under control-only spillover at ψ = 0.5 with ρ = 0, SRS MSE is 0.133 and BSS is 0.226.

- At the same ψ with ρ = 0.01, the BSS mean is 0.133 and the SRS mean is 0.244. The two means approach one another at ψ = 0.8.

<!-- Source: saved assignment ranks. -->
:::

## Backup &middot; Two to six BSS assignments limit randomization tests {.backup-slide data-menu-title="B: Randomization tests" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/fig_assignment_sets.png" alt="Few BSS assignments give exact randomization tests coarse resolution" style="max-height: 755px;">

::: {.notes}
- **Question: What does a restricted assignment set mean for randomization inference?** Randomization-based tests compare the observed statistic with its values over the assignment set. With only two to six BSS assignments, the reference distribution is coarse.

- The simulation conditions on one realized assignment and uses the spatial lag likelihood, so it assesses point estimation. Interval coverage would need a separate study. More subjects per cluster add observations under the realized assignment and leave the assignment set and column rank unchanged.

<!-- Chapter 2, lines 1246–1260. -->
:::

## Backup &middot; Dropping exposed controls removes exposure variation {.backup-slide data-menu-title="B: Buffer zones" data-footer-part="Backup - Part I"}

<img class="fig-full" src="../figures/fig_buffer_zone_rook.png" alt="Dropping exposed controls removes exposure variation" style="max-height: 755px;">

::: {.notes}
- **Question: What about buffer zones?** Removing exposed controls changes the comparison group. If every retained unit is unexposed, ψ has no variation from which to estimate it, and any structural interpretation of treatment still depends on the retained design and model.

<!-- Part I rehearsal question Q08. -->
:::

## Backup &middot; What to measure before assigning a real trial {.backup-slide data-menu-title="B: Trial planning" data-footer-part="Backup - Part I"}

- Map the service units and the relationships that carry the program.
- Specify how exposure should vary within an arm.
- Check plausible spillover and dependence before restricting the assignment set.

::: {.notes}
- **Question: What should we learn from trial collaborators before assigning a real trial?** Borders are one starting point. Courts, officers and providers may connect areas that do not touch, so we would map those relationships and check plausible spillover and dependence before restricting the assignment set.

<!-- Part I rehearsal question Q15. -->
:::
