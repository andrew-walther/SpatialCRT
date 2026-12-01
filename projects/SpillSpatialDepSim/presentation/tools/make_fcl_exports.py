#!/usr/bin/env python3
"""make_fcl_exports.py

Purpose: export Dr. Lin's conference deck to PowerPoint and PDF with the same look as the HTML.
Author: Andrew Walther
Created: 2026-12-01
Dependencies: python-pptx, Pillow, Google Chrome (headless)

Run from the SpillSpatialDepSim project root after rendering the deck:
    python3 presentation/tools/make_fcl_exports.py

Each slide is a 1920 x 1080 screenshot of the rendered HTML, so the PowerPoint and PDF match the
HTML exactly. The PowerPoint slides are pictures (not editable text); the speaker notes from the
deck are in each slide's notes pane. Revision: edit the .qmd (or the standalone deck), rerun
make_fcl_talk.py, render, then rerun this script.
"""
import re
import subprocess
import tempfile
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.util import Inches

QUARTO = "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/quarto"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
DIR = Path("presentation/fcl-conference-talk").resolve()
STEM = "spillover_lin_talk"


def notes_by_slide():
    """Evaluated speaker notes, one string per slide, from the keep-md output."""
    subprocess.run([QUARTO, "render", STEM + ".qmd", "-M", "keep-md:true"], cwd=DIR, check=True, capture_output=True)
    md = (DIR / (STEM + ".revealjs.md")).read_text().split("\n---\n", 1)[1]
    lines, slides, in_fence = md.split("\n"), [], False
    starts = []
    for i, line in enumerate(lines):
        if line.startswith("```"):
            in_fence = not in_fence
        if not in_fence and line.startswith("## "):
            starts.append(i)
    chunks = ["\n".join(lines[a:b]) for a, b in zip(starts, starts[1:] + [len(lines)])]
    out = []
    for c in chunks:
        m = re.search(r"::: \{\.notes\}\n(.*?)\n:::", c, flags=re.S)
        text = m.group(1) if m else ""
        text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
        text = re.sub(r"^- ", "", text, flags=re.M)
        out.append(re.sub(r"\n{3,}", "\n\n", text).strip())
    (DIR / (STEM + ".revealjs.md")).unlink()
    return out


def main():
    notes = notes_by_slide()
    html = DIR / (STEM + ".html")
    n = html.read_text().count("<section")
    assert n == len(notes), (n, len(notes))
    with tempfile.TemporaryDirectory() as tmp:
        shots = []
        for i in range(n):
            png = Path(tmp) / ("s%02d.png" % i)
            subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--window-size=1920,1080",
                            "--virtual-time-budget=7000", "--screenshot=" + str(png), "file://%s#/%d" % (html, i)],
                           check=True, capture_output=True)
            shots.append(png)
        prs = Presentation()
        prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
        blank = prs.slide_layouts[6]
        for png, note in zip(shots, notes):
            slide = prs.slides.add_slide(blank)
            slide.shapes.add_picture(str(png), 0, 0, width=prs.slide_width, height=prs.slide_height)
            slide.notes_slide.notes_text_frame.text = note
        prs.save(DIR / (STEM + ".pptx"))
        imgs = [Image.open(p).convert("RGB") for p in shots]
        imgs[0].save(DIR / (STEM + ".pdf"), save_all=True, append_images=imgs[1:], resolution=144.0)
    print("slides:", n, "->", STEM + ".pptx and .pdf")


if __name__ == "__main__":
    main()
