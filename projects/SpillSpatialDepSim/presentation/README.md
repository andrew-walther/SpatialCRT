# Spillover and spatial dependence presentations

| Folder | Talk | Date | Status and render source |
|---|---|---|---|
| [standalone/](standalone/) | Full spillover talk | December 2026 | Revised standalone deck for rehearsal. Render `spillover_talk.qmd`. |
| [prelim-slides/](prelim-slides/) | Prelim Part I | 2026-12-07 | The trim follows review of the standalone. |
| [fcl-conference-talk/](fcl-conference-talk/) | Dr. Lin's 15-minute conference talk (no backup slides) | December 2026 | Built from the standalone talk by `tools/make_fcl_talk.py` (rerun after fixing the standalone). Exports to PowerPoint and PDF: `tools/make_fcl_exports.py`. |
| [archive/](archive/) | Replaced decks, reviews, and outlines | October–November 2026 | Reference copies. Open the saved HTML. |

From a talk folder, run the command below with the talk's source filename.
Press **S** in the rendered HTML to open speaker view.

```sh
PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" \
  /Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto render spillover_talk.qmd
```

The talk folders use the shared `figures/`, `theme/`, and `tools/` at this
level. From the project root, run `Rscript presentation/tools/make_figures.R`
to rebuild the figures from saved results.

The standalone's setup also checks the control-exposure split from the saved
2×4 assignments. The standalone has a local copy of the SUDDEN deck CSS in its theme folder. Run
`Rscript presentation/tools/make_standalone_review_figures.R` from the project
root to regenerate its updated figures from the saved results and cached
county boundaries. The [fix report](standalone/reviews/2026-11-28-fix-report.md)
records the timing and the saved result sources. The
[second fix report](standalone/reviews/2026-11-28-fix2-report.md) covers the
larger MSE plots and the checkerboard explanation for both spillover regimes.

The standalone simulation slide uses a nested flowchart to show replication
within each allocation and how allocation-level MSE is compared across designs.
Edit the flowchart and equation in the standalone Quarto source. Its layout is
in `standalone/theme/deck.css`.

**Dr. Lin follow-ups (2026-12-05).** The error-scatter slide uses
`figures/prelim_risk_dependence.png` (labeled SRS mean and a thumbnail inset of
the two largest-error allocations) in the prelim, standalone and conference
decks. `tools/make_part1_followup_figures.R` builds it, the outlier backup
slides' figures and `figures/followup_*.csv`; run it from the project root. The
prelim deck moved the "where BSS ranks" slide to backup and trimmed the
neighbor-definition script to save time. The standalone and conference decks
keep both slides in the main talk.
