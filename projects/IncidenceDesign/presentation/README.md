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

The annual accuracy and incidence-coefficient figures can be regenerated from the
IncidenceDesign directory with `Rscript presentation/tools/make_standalone_review_figures.R`.
The [fix report](standalone/reviews/2026-11-28-fix-report.md) records the reach-table source and the other review changes.
