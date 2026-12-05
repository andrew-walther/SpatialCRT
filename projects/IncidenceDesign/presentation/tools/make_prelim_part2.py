#!/usr/bin/env python3
"""make_prelim_part2.py

Purpose: build the prelim Part II deck (presentation/prelim-slides/part2_incidence.qmd) and its
slide map from the approved standalone deck (presentation/standalone/incidence_design_talk.qmd).
Author: Andrew Walther
Created: 2026-12-01

Run from the IncidenceDesign project root:  python3 presentation/tools/make_prelim_part2.py

What it does (author decisions, 2026-12-01):
  - drops the title, agenda and thank-you slides (the combined deck has one of each);
  - drops "Spillover lets treatment in one cluster change outcomes" and "Spatial CRT analysis
    methods exist, but guidance is lacking" (Part I covers both) and puts a short bridge slide
    ("Prior work" and "Extensions to the method") after the pilot-study slide;
  - keeps the spillover-regime slide with a shorter script (proportional spillover, queen
    neighbors), and frames the outcome-model script as Part I's model plus the incidence term;
  - adds a Part II divider, prefixes footer labels with "Part II", recomputes the speaker-note
    running times within the part, and marks where the backup slides start.
HISTORICAL (2026-12-05): this script produced the first prelim Part II. Since then
prelim-slides/part2_incidence.qmd has been revised by hand and is the source of truth; the
standalone deck was rebuilt from it. Do not rerun this script: it would overwrite those revisions.
"""
import re
from pathlib import Path

SRC = Path("presentation/standalone/incidence_design_talk.qmd")
OUT = Path("presentation/prelim-slides/part2_incidence.qmd")
MAP = Path("presentation/prelim-slides/slide-map.md")

DROP = {
    "title": '.title-slide-custom',
    "agenda": '## Agenda',
    "thanks": '## Thank you!',
    "backup-divider": '.section-divider',
    "spillover-examples": '## Spillover lets treatment in one cluster change outcomes',
    "design-gap": '## Spatial CRT analysis methods exist, but guidance is lacking',
}
DROP_REASON = {
    "title": "The combined deck has one title slide.",
    "agenda": "The combined deck has one agenda.",
    "thanks": "The combined deck has one thank-you slide.",
    "backup-divider": "The combined deck has one backup divider, then one per part.",
    "spillover-examples": "Same bed-net and deworming examples as Part I (slide 4); citations now sit in the Part I cards.",
    "design-gap": "Part I states the gap; the bridge slide gives the prior work and the extensions.",
}

DIVIDER = '''## {.section-divider data-background-color="#13294B" data-menu-title="Part II" data-footer-part="Part II"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Part II</span>
Spatial CRT - Incidence
<span class="divider-sub">Sampling designs when incidence varies across space</span>
</div>
:::

::: {.notes}
[0.25 min | running 0.25]

- Part I asked whether the allocation rule matters when spillover and spatial dependence are present. Part II asks what changes when the places also differ in disease incidence.
:::

'''

BRIDGE = '''## Part II extends the Part I design comparison to heterogeneous incidence {data-menu-title="Prior work and extensions" data-footer-part="Background"}

::: {.bridge}
::: {.card}
<h3>Prior work</h3>

- Compared simple random sampling with block stratified sampling
- Small regular grids: 2×4, 3×3 and 3×4
- Spatial lag model with spillover ($\\psi$) and spatial dependence ($\\rho$)
- Judged by average error and the worst allocations
:::
<div class="arrow">&rarr;</div>
::: {.card .navy}
<h3>Extensions to the method</h3>

- Heterogeneous disease incidence, with an incidence term ($\\tau$) in the model
- Six candidate designs that use incidence, geography, or both
- A 100-cluster grid, then a case study of 58 North Carolina community college service areas
- Interval coverage and worst-decile error as added criteria
:::
:::

::: {.notes}
[0.75 min | running 0]

- In Part I we compared simple random sampling with block stratified sampling on small regular grids. The model was a spatial lag model with spillover and spatial dependence, and we judged the rules by average error and by the worst allocations.

- This project keeps that framework and extends it in four ways. The places now differ in disease incidence, so the model gains an incidence term. We compare six candidate designs that use incidence, geography or both. We move from small grids to a 100-cluster grid, then to a case study of the 58 North Carolina community college service areas. And we add interval coverage and the worst-decile error to the criteria.

<!-- Bridge slide for the prelim only; the content comes from the Part I deck and Chapter 3 (Background and Aims). -->
:::

'''

REGIME_NOTES = '''::: {.notes}
[0.5 min | running 0]

- Part I defined the two spillover regimes, so this slide only notes what carries into this project. Spillover is proportional: the gain grows with the share of treated neighbors.

- Part I used rook neighbors on its grids. This project uses queen neighbors, which share an edge or a corner, as the primary definition, and rook neighbors appear as a sensitivity analysis.

<!-- Chapter 3 lines 73–87 and archived Part II slide II.4. -->
:::
'''

SAR_INTRO = ("- This is the spatial lag model from Part I with one new term. Tau times X adds the incidence rates, "
             "so a cluster with higher incidence can have a different outcome before any spatial propagation. "
             "Beta, psi and rho keep the meanings they had in Part I.\n\n")


def split_slides(text):
    """Return (preamble, [slide texts]); slides start at '## ' lines outside code fences."""
    lines = text.split("\n")
    in_fence = False
    starts = []
    for i, line in enumerate(lines):
        if line.startswith("```"):
            in_fence = not in_fence
        if not in_fence and line.startswith("## "):
            starts.append(i)
    pre = "\n".join(lines[:starts[0]])
    slides = ["\n".join(lines[a:b]) for a, b in zip(starts, starts[1:] + [len(lines)])]
    return pre, slides


def heading(slide):
    return slide.split("\n", 1)[0]


def label(h):
    """Slide title for the map; untitled slides use their menu title."""
    title = h.replace("## ", "", 1)
    title = "" if title.startswith("{") else title.split(" {")[0].strip()
    if title:
        return title
    if "section-divider" in h:
        return "Backup divider"
    m = re.search(r'data-menu-title="([^"]*)"', h)
    return (m.group(1) if m else "(untitled)") + " slide"


def main():
    text = SRC.read_text()
    pre, slides = split_slides(text)
    pre = pre.replace("theme/standalone.css]", "../standalone/theme/standalone.css]")
    assert "../standalone/theme/standalone.css" in pre

    main_slides, backup_slides, dropped = [], [], []
    seen_backup = False
    for s in slides:
        h = heading(s)
        hit = next((k for k, v in DROP.items() if v in h), None)
        if hit:
            dropped.append((hit, h))
            continue
        if ".backup-slide" in h:
            seen_backup = True
        (backup_slides if seen_backup else main_slides).append(s)

    # Bridge slide goes after the pilot-study slide; divider goes first.
    out_main = [DIVIDER]
    for s in main_slides:
        h = heading(s)
        if 'data-menu-title="Spillover regimes"' in h:
            s = re.sub(r"::: \{\.notes\}.*", REGIME_NOTES, s, flags=re.S)
        if 'data-menu-title="Outcome model"' in h:
            s = s.replace("::: {.notes}\n[1.25 min | running 7]\n\n", "::: {.notes}\n[1.25 min | running 0]\n\n" + SAR_INTRO, 1)
            assert SAR_INTRO in s
        out_main.append(s.rstrip("\n") + "\n\n")
        if 'data-menu-title="Trial question"' in h:
            out_main.append(BRIDGE)

    # Footer labels: "Methods" -> "Part II · Methods"; backup -> "Backup - Part II".
    def relabel(chunk, backup=False):
        def f(m):
            val = m.group(1)
            if val == "" or val.startswith("Part II"):
                return m.group(0)
            return 'data-footer-part="%s"' % ("Backup - Part II" if backup else "Part II - " + val)
        return re.sub(r'data-footer-part="([^"]*)"', f, chunk)

    main_text = relabel("".join(out_main))
    backup_text = relabel("".join(b.rstrip("\n") + "\n\n" for b in backup_slides), backup=True)

    # Recompute running times within the part (main slides only).
    total = [0.0]
    def timing(m):
        total[0] += float(m.group(1))
        return "[%s min | running %g]" % (m.group(1), round(total[0], 2))
    main_text = re.sub(r"\[([0-9.]+) min \| running [0-9.]+\]", timing, main_text)

    marker = "<!-- PRELIM-BACKUP-START: Part II backup slides follow; the combined deck adds one divider before them. -->\n\n"
    OUT.write_text(pre.rstrip("\n") + "\n\n" + main_text + marker + backup_text)

    # Slide map.
    titles = [heading(s).replace("## ", "", 1).split(" {")[0] for s in slides]
    lines = ["# Slide map: prelim Part II from the standalone Part II deck", "",
             "Generated by `presentation/tools/make_prelim_part2.py` (2026-12-01). Fix slides in the standalone deck",
             "and rerun the script; do not edit `part2_incidence.qmd` by hand.", "",
             "Main part: %g minutes of speaker-note time (divider, %d content slides)." % (round(total[0], 2), len(main_slides)), "",
             "## Dropped from the prelim part (still in the standalone deck)", ""]
    for k, h in dropped:
        lines.append("- %s: %s" % (label(h), DROP_REASON[k]))
    lines += ["", "## Added", "",
              "- Divider: Part II · SpatialCRT: Incidence.",
              "- Bridge slide \"Part II extends the Part I design comparison to heterogeneous incidence\" (after the pilot-study slide).",
              "", "## Script changes", "",
              "- Spillover-regime slide: shortened to proportional spillover and queen versus rook neighbors.",
              "- Outcome-model slide: the script says the model is Part I's with an incidence term added.",
              "", "## Kept in the main part", ""]
    for s in main_slides:
        lines.append("- " + label(heading(s)))
    lines += ["", "## Backup (kept as in the standalone deck)", ""]
    for s in backup_slides:
        lines.append("- " + label(heading(s)))
    MAP.write_text("\n".join(lines) + "\n")
    print("main minutes:", round(total[0], 2), "| main slides:", len(main_slides), "| backup:", len(backup_slides))


if __name__ == "__main__":
    import sys
    # Since 2026-12-03 the prelim part deck is edited directly (speaker-note rewrite); rerunning
    # this script would overwrite those edits, so it needs --force.
    if "--force" not in sys.argv:
        sys.exit("Refusing to overwrite %s: it is now edited by hand. Pass --force to regenerate it "
                 "from the standalone deck." % OUT)
    main()
