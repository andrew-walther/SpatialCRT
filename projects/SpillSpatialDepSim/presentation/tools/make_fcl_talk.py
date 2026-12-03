#!/usr/bin/env python3
"""make_fcl_talk.py

Purpose: build Dr. Lin's 15-minute conference deck (presentation/fcl-conference-talk/
spillover_lin_talk.qmd) and its slide map from the approved standalone Part I deck
(presentation/standalone/spillover_talk.qmd). The conference deck has no backup slides.
Author: Andrew Walther
Created: 2026-12-01

Run from the SpillSpatialDepSim project root:  python3 presentation/tools/make_fcl_talk.py

Author decisions (2026-12-01): a slightly trimmed copy of the standalone deck fits the 15-minute
slot; Feng-Chang Lin presents, with Andrew Walther and Tonya Van Deinse as authors; Dr. Van Deinse's
NIMH and Bureau of Justice Assistance funding stays on the closing slide; no backup slides.
The standalone deck is the source of truth: fix slides there and rerun this script.
"""
import re
from pathlib import Path

SRC = Path("presentation/standalone/spillover_talk.qmd")
OUT = Path("presentation/fcl-conference-talk/spillover_lin_talk.qmd")
MAP = Path("presentation/fcl-conference-talk/slide-map.md")

PAGETITLE = "Spatial cluster randomized trials - sampling design with spillover effects & spatial dependence"
FOOTER = "Feng-Chang Lin &middot; Spatial cluster randomized trials"

TITLE = '''## {.title-slide-custom data-menu-title="Title" data-footer-part=""}

<h1 class="talk-title" style="font-size: 1.65em; line-height: 1.16; margin: 1.75em auto 0.65em; max-width: 1450px; text-align: center;">Spatial cluster randomized trials -<br>sampling design with spillover effects &amp; spatial dependence</h1>

<p style="text-align:center; color:var(--unc-navy); font-size:1.05em;">Andrew Walther &middot; Tonya Van Deinse &middot; Feng-Chang Lin</p>

<p class="title-meta" style="text-align:center; margin-top:1.5em;"><strong>Presented by Feng-Chang Lin</strong><br>Department of Biostatistics, University of North Carolina at Chapel Hill</p>

::: {.notes}
[0.25 min | running 0.25]

When a trial assigns whole geographic areas to an intervention, which areas should it treat? We studied how that choice affects estimation when treatment can reach neighboring areas and their outcomes are related.
:::

'''

AGENDA = '''## Agenda {#outline data-menu-title="Agenda" data-footer-part=""}

<div class="agenda-rows" style="margin-top: 0.8em;">
<div class="agenda-row"><span class="agenda-num">&bull;</span><span class="agenda-name">Background</span><span>Cluster trials of places, spillover and spatial dependence</span></div>
<div class="agenda-row"><span class="agenda-num">&bull;</span><span class="agenda-name">Methods</span><span>Treatment assignment rules, the spillover mechanism, and the spatial lag model</span></div>
<div class="agenda-row"><span class="agenda-num">&bull;</span><span class="agenda-name">Results</span><span>Average estimation error, treatment allocation risk, and treatment exposure by design</span></div>
<div class="agenda-row"><span class="agenda-num">&bull;</span><span class="agenda-name">Application</span><span>Assigning North Carolina judicial districts</span></div>
<div class="agenda-row"><span class="agenda-num">&bull;</span><span class="agenda-name">Discussion</span><span>Takeaways, limitations, and future work</span></div>
</div>

::: {.notes}
[0.25 min | running 0.5]

- We start with why nearby areas matter, the two ways neighboring areas can be related, and what a cluster trial assigns. In the methods, I'll compare two ways to assign areas, define which clusters spillover reaches, and describe the spatial lag model. The results look at average error, at the risk of drawing a poor allocation, and at which clusters each design exposes. Then I'll apply the findings to the North Carolina judicial districts and close with takeaways, limitations and future work.
:::

'''

CLOSING = '''## Acknowledgments and questions {data-menu-title="Questions" data-footer-part="Q & A"}

:::: {.columns .thanks-cols}
::: {.column}
#### Collaborators
Andrew Walther<br/>
Tonya Van Deinse

#### Paper
Walther A, Van Deinse T, Lin F-C. *BMC Med Res Methodol*. 2026. doi:10.1186/s12874-026-02968-0
:::

::: {.column}
#### Funding
National Institute of Mental Health, K01MH129619 (Tonya Van Deinse)<br/>
Bureau of Justice Assistance, 15PBJA-24-GG-01896-PRJH (NC Department of Adult Correction)
:::
::::

<p class="questions-welcome">Questions welcome</p>

::: {.notes}
[0.25 min | running 0.25]

- Thank you to Andrew Walther and Tonya Van Deinse, and to the North Carolina Department of Adult Correction. I welcome your questions.
:::
'''

# (heading prefix, minutes override or None, text prepended to the notes or None, text appended or None)
KEEP = [
    ("## Trials of community programs assign whole areas", None, None, None),
    ("## Neighboring outcomes can be similar for two reasons", None, None, None),
    ("## Block stratified sampling isolates treated clusters", 1.25,
     "The question is how the treatment assignment rule affects estimation error when spillover and spatial dependence are both present. "
     "We compare two rules. Simple random sampling, which I will call SRS, randomly chooses a balanced allocation of treatment and control, so every balanced allocation is equally likely. "
     "Block stratified sampling, or BSS, restricts the choice to allocations in which treated areas are kept apart from each other.", None),
    ("## The spillover mechanism determines which clusters are affected", None,
     "First, neighbors. Two clusters are neighbors when they share an edge, which is the rook definition, and the same rook neighbors determine which outcomes enter a cluster's spatial lag. "
     "For a real trial, the neighbor definition would have to reflect how officers, courts and treatment providers interact.", None),
    ("## The Spatial Autoregressive (SAR) lag model estimates", 1.25, None,
     "We simulate outcomes for every balanced allocation on three small grids, 2×4, 3×3 and 3×4, under both spillover mechanisms and several values of ψ and ρ, and fit this model to each simulated data set. "
     "We then summarize the mean squared error of the intervention estimate for SRS and for BSS."),
    ("## Block stratified sampling lowers average error under control-only", None, None, None),
    ("## Random sampling has smaller average error when spillover affects both arms", None, None, None),
    ("## BSS allocations (\"checkerboards\") expose every control cluster", None, None, None),
    ("## Under spatial dependence, BSS avoids the largest-error allocations", None, None, None),
    ("## Block stratified sampling on the judicial district map", 1.25, None, None),
    ("## The expected spillover mechanism should guide the assignment rule", None, None, None),
    ("## Design guidance is limited by binary exposure setup", 0.75, None, None),
]


def split_slides(text):
    lines = text.split("\n")
    in_fence, starts = False, []
    for i, line in enumerate(lines):
        if line.startswith("```"):
            in_fence = not in_fence
        if not in_fence and line.startswith("## "):
            starts.append(i)
    pre = "\n".join(lines[:starts[0]])
    return pre, ["\n".join(lines[a:b]) for a, b in zip(starts, starts[1:] + [len(lines)])]


def heading(s):
    return s.split("\n", 1)[0]


def title_of(h):
    t = h.replace("## ", "", 1)
    return "" if t.startswith("{") else t.split(" {")[0].strip()


def edit_notes(slide, minutes, prepend, append):
    m = re.search(r"::: \{\.notes\}\n\[([0-9.]+) min \| running [0-9.]+\]\n\n", slide)
    assert m, "no timed notes in " + heading(slide)
    head = "::: {.notes}\n[%s min | running 0]\n\n" % (("%g" % minutes) if minutes else m.group(1))
    if prepend:
        head += "- " + prepend + "\n\n"
    slide = slide[:m.start()] + head + slide[m.end():]
    if append:
        # add before the closing ':::' of the notes block (last ':::' line of the slide)
        idx = slide.rstrip().rfind("\n:::")
        slide = slide[:idx].rstrip("\n") + "\n\n- " + append + "\n" + slide[idx:]
    return slide


def main():
    pre, slides = split_slides(SRC.read_text())
    pre = pre.replace("theme/deck.css]", "../standalone/theme/deck.css]")
    pre = re.sub(r'pagetitle: "[^"]*"', 'pagetitle: "%s"' % PAGETITLE, pre)
    pre = pre.replace("Andrew J Walther &middot; December 2026", FOOTER)
    assert FOOTER in pre and "../standalone/theme/deck.css" in pre

    kept = []
    for prefix, minutes, prepend, append in KEEP:
        match = [s for s in slides if heading(s).startswith(prefix)]
        assert len(match) == 1, prefix
        kept.append(edit_notes(match[0], minutes, prepend, append))

    body = TITLE + AGENDA + "".join(s.rstrip("\n") + "\n\n" for s in kept) + CLOSING
    total = [0.0]
    def timing(m):
        total[0] += float(m.group(1))
        return "[%s min | running %g]" % (m.group(1), round(total[0], 2))
    body = re.sub(r"\[([0-9.]+) min \| running [0-9.]+\]", timing, body)
    OUT.write_text(pre.rstrip("\n") + "\n\n" + body)

    kept_titles = {title_of(heading(s)) for s in kept}
    cut = [title_of(heading(s)) or "(untitled)" for s in slides
           if title_of(heading(s)) and title_of(heading(s)) not in kept_titles
           and not title_of(heading(s)).startswith("Backup") and title_of(heading(s)) not in ("Agenda", "Thank you!")]
    lines = ["# Slide map: Dr. Lin's conference deck from the standalone Part I deck", "",
             "Generated by `presentation/tools/make_fcl_talk.py` (2026-12-01). Fix slides in the standalone deck and rerun",
             "the script; do not edit `spillover_lin_talk.qmd` by hand. The deck has no backup slides.", "",
             "Speaker-note time: %g minutes (title, agenda, %d content slides, closing)." % (round(total[0], 2), len(kept)), "",
             "## Kept (standalone slides, in order)", ""]
    lines += ["- " + title_of(heading(s)) for s in kept]
    lines += ["", "## Cut from the standalone main talk (a conference slot is 15 minutes)", ""]
    lines += ["- " + t for t in cut]
    lines += ["", "## Changed", "",
              "- Title, agenda and closing slides are written for this talk (Feng-Chang Lin presents; Dr. Van Deinse's funding and the paper citation are on the closing slide).",
              "- Notes added to carry material from the cut slides: the research question and the two rules (assignment slide), the rook neighbor definition (spillover slide), and the simulation design (model slide).",
              "- Backup slides are not included."]
    MAP.write_text("\n".join(lines) + "\n")
    print("minutes:", round(total[0], 2), "| content slides:", len(kept), "| cut:", len(cut))


if __name__ == "__main__":
    main()
