# Slides dropped from the standalone spillover deck (2026-12-01)

Author: Andrew Walther

The two slides below were replaced by one merged slide, "The expected spillover
mechanism should guide the assignment rule" (Discussion). Their source is kept
here as cut material. Both are recoverable from git history before the commit
that merged them.

## Dropped slide 20

```markdown
## The expected spillover mechanism should guide treatment assignment in probation studies {#expected-spillover-guides-assignment-in-the-probation-trials data-menu-title="Trial guidance" data-footer-part="Application"}

<div class="take-home" style="margin-top: 0.4em; font-size: 1.3em; padding: 0.7em 1em;"><strong>Key Consideration</strong><br/>How is spillover expected to propagate?</div>

::: {.cards .two style="font-size: 1.15em; margin-top: 0.8em;"}
::: {.card}
<h3>Mainly into controls</h3>

Consider BSS within divisions if shared courts and providers also make outcomes spatially dependent.
:::
::: {.card .navy}
<h3>Into both arms</h3>

Use SRS as a starting point as it had lower average error in all both arms settings that we simulated.
:::
:::

::: {.card .amber style="margin-top: 0.9em; font-size: 1.15em;"}
<h3>If the study also needs a spillover estimate</h3>

Before restricting assignments, check that exposure varies among controls. A checkerboard exposes every control, which ties the treatment estimate to spillover.
:::

::: {.notes}
[1.25 min | running 22]

- For the probation trials, the first question is where the program is likely to spread, which is the key consideration at the top of the slide. If untreated districts mainly learn from nearby intervention districts, and the districts also share courts or providers, the controls-only scenario with spatial dependence is the closer comparison. We would consider BSS within the divisions with that expectation. If treated districts also benefit from one another’s training, the simulations support SRS as the starting point.

- The bottom box gives a separate criterion. If the trial needs a treatment effect and a spillover effect, its assignment should leave exposure variation among controls. On the two rectangular grids BSS gives the checkerboards we saw earlier. Under either spillover regime the fitted treatment coefficient combines the two effects. For the proposed trial, we would screen allowable assignments for exposure variation and then compare the spread of error among those that remain.
- These boxes address design before recruitment. We would write the exposure rule and the target effect into the trial protocol, then simulate candidate assignments using the proposed units and network. That check would let the team see the trade-off before the actual random draw.

<!-- Sources: Chapter 2 lines 997–1015 and 1173–1277. Saved 2×4 assignment results. -->
:::

```

## Dropped slide 21

```markdown
## The expected spillover mechanism should guide the assignment rule {#match-the-assignment-rule-to-where-spillover-is-expected-to-reach data-menu-title="Take-home" data-footer-part="Discussion"}

<div class="take-home light" style="font-size: 0.85em; padding: 0.3em 0.9em; margin: 0.2em 0 0.4em;">
<ul>
<li>The assignment rule with lower average error depends on which clusters spillover reaches.</li>
<li>In the 2×4 grid with control-only spillover and spatial dependence, BSS avoided the largest single-allocation errors.</li>
<li>Consideration: a pure “checkerboard” design exposes every control, meaning β̂ ≈ <span style="white-space: nowrap;">β − ψ</span> without spatial dependence.</li>
</ul>
</div>

::: {.cards .two style="margin-top: 0.3em; font-size: 0.88em; line-height: 1.25;"}
::: {.card}
<h3>Controls only</h3>

- Under spatial dependence, BSS had lower average error on all three grids.
- At ψ = `r co_high$Psi`, the means were nearly equal on the rectangular grids.
- Without spatial dependence, the comparison varied by grid.
:::
::: {.card .navy}
<h3>Both arms</h3>

- SRS had lower average estimation error in all settings considered.
:::
:::

<div class="callout-center" style="font-size: 0.85em; margin-top: 0.4em;">Worst MSE in the 2×4 controls-only example at ψ = `r co_dep$Psi`, generating ρ = `r co_dep$Rho`: `r f2(co_dep$SRS_max)` SRS, `r f2(co_dep$BSS_max)` BSS</div>

<p class="src">Walther, Van Deinse, and Lin. <em>BMC Medical Research Methodology</em>, 2026. doi:10.1186/s12874-026-02968-0.</p>

::: {.notes}
[1 min | running 23]

- The result depends on both spillover and spatial dependence. When spillover reached controls only and outcomes were spatially dependent, block stratification had lower average error on all three grids. The difference was small at the largest spillover strength on the rectangular grids. Without spatial dependence, the comparison varied by grid. When spillover reached both arms, simple random sampling had lower mean error in all settings.

- One consideration goes with this guidance. On the rectangular grids, the checkerboards expose every control and no treated cluster. Under either regime the fitted treatment coefficient combines treatment and spillover as beta minus psi. For a study with one realized assignment, we would look at the average error, the high-error draws and whether the assignment gives us a way to separate the two effects.

<!-- Chapter 2 lines 1069–1172 and saved assignment ranks. -->
:::

```
