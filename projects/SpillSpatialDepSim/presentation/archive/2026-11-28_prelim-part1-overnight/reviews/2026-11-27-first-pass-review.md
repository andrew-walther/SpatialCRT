# Part I first-pass review

Author: Andrew Walther

Committee and audience review of build commit `a836da4`. It contains 31 rendered sections and notes through 19.0 minutes. The layout check found no slide-level overflow at 1920 × 1080. Evidence refers to the source in that commit.

| Slide | Problem | Evidence | Proposed fix | Priority | Status |
|---|---|---|---|---|---|
| I.1 | The centered portrait exhibit uses less height than the content area allows. | Slide I.1, 597 × 672 rendered pixels | Enlarge within the shared slide frame. | SHOULD | Applied |
| I.2, I.7–I.9 | The title and caption together exceed the text guide. | Rendered slides I.2 and I.7–I.9, 27–29 words | Shorten headings and parameter captions while retaining all comparisons and citations. | SHOULD | Applied |
| I.4 | The script defines binary exposure and leaves outcome propagation implicit. | Source lines 153–155 and Chapter 2 lines 515–525 | Distinguish local exposure from propagation through the spatial lag. | SHOULD | Applied |
| I.5 | The notes can imply that the estimator uses cluster-averaged outcomes and omit the setting for the scale comparison. | Source lines 176–180 and October 28 rho scale note lines 8–29 | Distinguish the model's cluster-level display from subject-level fitting and name the saved 2×4 setting. | SHOULD | Applied |
| I.6 | The MSE definition can be read as an exact finite-replicate decomposition with sample variance. | Source lines 189–198 and simulation MSE calculation | Give the repeated-sampling identity and explain the empirical average of squared errors. | SHOULD | Applied |
| I.7–I.8 | The figures use separate vertical scales. The reason for identical BSS exposure extends beyond the rectangular checkerboards. | Slides I.7–I.8 and Chapter 2 lines 724–754 and 793–806 | Explain the within-panel comparison and state the treated-neighbor rule across the grids. | SHOULD | Applied |
| I.9 | Additional aliasing under both-arms exposure is left implicit. | Source line 244 and result loader lines 136–145 | Explain the intercept alias when every cluster is exposed and preserve the treatment distinction. | SHOULD | Applied |
| I.10–I.11 | A plot mean and the meaning of division strata need oral cues. | Slides I.10–I.11 | Name the dashed SRS mean and describe grouping districts by division before assignment. | SHOULD | Applied |
| I.12 | The guidance overgeneralizes the reported scenario results and does not distinguish lower simulated MSE from separate identification. | Guidance exhibit, source lines 287–289, and Chapter 2 lines 1153–1164 | Scope the display to simulated settings and explain when to require separate estimates. | MUST | Applied |
| I.13 | The exact credit puts the slide above the approximate text guide. | I.13, 38 rendered words with the paper credit | Preserve the required credit in small type. Moving it to notes would change the author decision. | SHOULD | Open |
| I-B6 | The backup needs to answer the question about extra within-cluster observations and inference. | Source line 377 and Q13 in the question bank | Explain assignment-set size, estimability, and the point-estimation scope. | SHOULD | Applied |
| I-B7 | The backup omits what subjects within a cluster share and the fitted-scale range. | Source line 387 and October 28 rho scale note lines 8–29 | Explain the subject-to-cluster relation, compute the scale comparison from the simulation inputs, and name the limits of the weighting comparison. | MUST | Applied |
| I-B9 | The two hypothetical assignment vectors are not fully defined aloud. | Source line 412 and Chapter 2 lines 507–525 | Define all other clusters treated versus all other clusters under control. | SHOULD | Applied |
| I-B12 | The legacy buffer figure has a clipped legend and depicts a different neighbor pattern. | Legacy fig_buffer_zone.png and the control-only rook rule | Draw the excluded edge neighbors and move the legend to the side. | MUST | Applied |
| I-B14 | The notes could identify the standard deviation more directly. | Source line 472 and result table labels | Say that the displayed standard deviation is of MSE across assignments. | SHOULD | Applied |
