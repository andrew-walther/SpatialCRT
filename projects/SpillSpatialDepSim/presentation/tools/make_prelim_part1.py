#!/usr/bin/env python3
"""make_prelim_part1.py

Purpose: build the prelim Part I deck (presentation/prelim-slides/part1_spillover.qmd) and its
slide map from the approved standalone deck (presentation/standalone/spillover_talk.qmd).
Author: Andrew Walther
Created: 2026-12-01

Run from the SpillSpatialDepSim project root:  python3 presentation/tools/make_prelim_part1.py

What it does (author decisions, 2026-12-01):
  - drops the title, agenda and thank-you slides (the combined deck has one of each);
  - moves "Findings are consistent across the larger grid settings" to the first backup slide,
    because the next main slide ("BSS tends to outperform SRS ...") makes the same point;
  - adds a Part I divider, prefixes footer labels with "Part I", recomputes the speaker-note
    running times within the part, and marks where the backup slides start.
The standalone deck is the source of truth: fix slides there and rerun this script.
"""
import re
from pathlib import Path

SRC = Path("presentation/standalone/spillover_talk.qmd")
OUT = Path("presentation/prelim-slides/part1_spillover.qmd")
MAP = Path("presentation/prelim-slides/slide-map.md")

DROP = {
    "title": ".title-slide-custom",
    "agenda": "## Agenda",
    "thanks": "## Thank you!",
    "backup-divider": ".section-divider",
}
DROP_REASON = {
    "title": "The combined deck has one title slide.",
    "agenda": "The combined deck has one agenda.",
    "thanks": "The combined deck has one thank-you slide.",
    "backup-divider": "The combined deck has one backup divider, then one per part.",
}
MOVE = "## Findings are consistent across the larger grid settings"

DIVIDER = '''## {.section-divider data-background-color="#13294B" data-menu-title="Part I" data-footer-part="Part I"}

::: {.center}
<div class="divider-inner">
<span class="divider-label">Part I</span>
Spatial CRT - Spillover
<span class="divider-sub">Spillover and spatial dependence in cluster randomized trials</span>
</div>
:::

::: {.notes}
[0.25 min | running 0.25]

- Part I asks how to assign treatment to clusters when neighboring clusters affect each other.
:::

'''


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


def as_backup(slide):
    """Turn the moved main slide into a backup slide: title prefix, class, no timing line."""
    h, rest = slide.split("\n", 1)
    title = h.replace("## ", "", 1).split(" {")[0]
    new_h = '## Backup &middot; %s {.backup-slide data-menu-title="B: Larger grids" data-footer-part="Backup"}' % title
    rest = re.sub(r"\[[0-9.]+ min \| running [0-9.]+\]\n\n", "- Use when asked whether the results hold on the larger grids.\n\n", rest, count=1)
    return new_h + "\n" + rest


def main():
    text = SRC.read_text()
    pre, slides = split_slides(text)
    pre = pre.replace("theme/deck.css]", "../standalone/theme/deck.css]")
    assert "../standalone/theme/deck.css" in pre

    main_slides, backup_slides, dropped, moved = [], [], [], []
    seen_backup = False
    for s in slides:
        h = heading(s)
        hit = next((k for k, v in DROP.items() if v in h), None)
        if hit:
            dropped.append((hit, h))
            if hit == "backup-divider":
                seen_backup = True
            continue
        if MOVE in h:
            moved.append(as_backup(s))
            continue
        (backup_slides if seen_backup else main_slides).append(s)
    assert len(moved) == 1

    def relabel(chunk, backup=False):
        def f(m):
            val = m.group(1)
            if val == "" or val.startswith("Part I"):
                return m.group(0)
            return 'data-footer-part="%s"' % ("Backup - Part I" if backup else "Part I - " + val)
        return re.sub(r'data-footer-part="([^"]*)"', f, chunk)

    main_text = relabel(DIVIDER + "".join(s.rstrip("\n") + "\n\n" for s in main_slides))
    backup_text = relabel("".join(b.rstrip("\n") + "\n\n" for b in moved + backup_slides), backup=True)

    total = [0.0]
    def timing(m):
        total[0] += float(m.group(1))
        return "[%s min | running %g]" % (m.group(1), round(total[0], 2))
    main_text = re.sub(r"\[([0-9.]+) min \| running [0-9.]+\]", timing, main_text)

    marker = "<!-- PRELIM-BACKUP-START: Part I backup slides follow; the combined deck adds one divider before them. -->\n\n"
    OUT.write_text(pre.rstrip("\n") + "\n\n" + main_text + marker + backup_text)

    lines = ["# Slide map: prelim Part I from the standalone Part I deck", "",
             "Generated by `presentation/tools/make_prelim_part1.py` (2026-12-01). Fix slides in the standalone deck",
             "and rerun the script; do not edit `part1_spillover.qmd` by hand.", "",
             "Main part: %g minutes of speaker-note time (divider, %d content slides)." % (round(total[0], 2), len(main_slides)), "",
             "## Dropped from the prelim part (still in the standalone deck)", ""]
    for k, h in dropped:
        lines.append("- %s: %s" % (label(h), DROP_REASON[k]))
    lines += ["", "## Moved to backup", "",
              "- Findings are consistent across the larger grid settings: the next main slide (\"BSS tends to outperform SRS under the control-only spillover mechanism\") makes the same point; the exception without spatial dependence stays on the backup slide.",
              "", "## Added", "", "- Divider: Part I · SpatialCRT: Spillover.", "", "## Kept in the main part", ""]
    for s in main_slides:
        lines.append("- " + label(heading(s)))
    lines += ["", "## Backup (kept as in the standalone deck)", ""]
    for s in moved + backup_slides:
        lines.append("- " + label(heading(s)))
    MAP.write_text("\n".join(lines) + "\n")
    print("main minutes:", round(total[0], 2), "| main slides:", len(main_slides), "| backup:", len(moved) + len(backup_slides))


if __name__ == "__main__":
    import sys
    # Since 2026-12-03 the prelim part deck is edited directly (speaker-note rewrite); rerunning
    # this script would overwrite those edits, so it needs --force.
    if "--force" not in sys.argv:
        sys.exit("Refusing to overwrite %s: it is now edited by hand. Pass --force to regenerate it "
                 "from the standalone deck." % OUT)
    main()
