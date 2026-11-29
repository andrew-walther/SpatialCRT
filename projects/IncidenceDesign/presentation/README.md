# Incidence design presentations

| Folder | Talk | Date | Status and render source |
|---|---|---|---|
| [standalone/](standalone/) | Incidence design practice talk | December 2026 | Revised standalone deck for rehearsal. Render `incidence_design_talk.qmd`. |
| [prelim-slides/](prelim-slides/) | Prelim Part II and rehearsal questions | 2026-12-07 | The trim follows review of the standalone. |
| [sudden-meeting-2026-10-29/](sudden-meeting-2026-10-29/) | SUDDEN project meeting | 2026-10-29 | Delivered. Open the saved HTML. |
| [archive/](archive/) | Replaced standalone and prelim drafts, reviews, and outlines | November 2026 | Reference copies. Open the saved HTML. |

From the standalone folder, render with RStudio's Quarto. Press **S** in the
rendered HTML to open speaker view.

```sh
PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" \
  /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render incidence_design_talk.qmd
```

The talk folders use the shared `figures/`, `theme/`, `data/`, and `tools/`
at this level. From the project root, run
`bash presentation/tools/refresh_figures.sh` to refresh the shared deck figures.

From the IncidenceDesign directory, rebuild the standalone exhibits with the
following scripts. They read saved aggregate results.

```sh
Rscript presentation/tools/make_standalone_review_figures.R
Rscript presentation/tools/deck_allocation_figure.R
Rscript presentation/tools/make_prelim2_main_figures.R
```

The [first fix report](standalone/reviews/2026-11-28-fix-report.md) records the
reach-table source. The [second fix report](standalone/reviews/2026-11-28-fix2-report.md)
covers the slide-size figures and design rules.
