#!/usr/bin/env python3
# ============================================================
# Script: build_companion.py
# Purpose: Build the prelim companion document (LaTeX and PDF) for one prelim part from the
#          speaker notes in the part .qmd plus the hand-written context in companion_content.py.
# Author: Andrew Walther
# Created: 2026-12-05 (adapted from multiomicsGEP's Rashid Lab companion builder)
# Dependencies: python3 standard library; pandoc (Markdown to LaTeX); xelatex (TinyTeX)
# ============================================================
"""Usage (from anywhere):

    PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH" python3 presentation/tools/build_companion.py

Writes prelim-slides/notes/part<N>_companion.tex and .pdf. Per-slide scripts and "Question"
answers come straight from the speaker notes in the part .qmd, so they stay in step with the
deck; backup slides follow the main slides with their question-first notes. The executive
summary, figure guides, glossary, cross-cutting questions and number-source table are in
companion_content.py (same folder). Every number in that file appears in the speaker notes or
in the source table, with the file it comes from.
"""
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_notes_view as nv  # noqa: E402
import companion_content as cc  # noqa: E402

OUT_TEX = nv.HERE / "notes" / f"{nv.QMD.name.split('_')[0]}_companion.tex"
RENDERED = nv.QMD.with_suffix(".revealjs.md")  # Quarto's rendered Markdown, inline R filled in


def use_rendered_notes():
    """Point build_notes_view at the rendered Markdown so inline `r ...` values appear as numbers.

    The .qmd notes hold inline R code; Quarto's .revealjs.md has the evaluated values with the
    same slide and notes structure. Stops if the rendered file is missing or older than the .qmd.
    """
    if not RENDERED.exists() or RENDERED.stat().st_mtime < nv.QMD.stat().st_mtime:
        raise SystemExit(f"{RENDERED.name} is missing or older than {nv.QMD.name}; re-render the deck first")
    nv.QMD = RENDERED


def md2tex(md):
    """Convert a Markdown fragment to LaTeX with pandoc (escapes special characters)."""
    r = subprocess.run(["pandoc", "-f", "markdown", "-t", "latex", "--wrap=none"],
                       input=md, capture_output=True, text=True, check=True)
    return r.stdout.strip()


def inline(md):
    """Inline Markdown to LaTeX."""
    return md2tex(md.strip())


PREAMBLE = r"""\documentclass[11pt]{article}
\usepackage{fontspec}
\setmainfont{Times New Roman}
\usepackage[margin=0.9in]{geometry}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{array}
\usepackage{needspace}
\usepackage{newunicodechar}
\newunicodechar{∘}{\ensuremath{\circ}}
\newunicodechar{⁻}{\ensuremath{^{-}}}
\newunicodechar{¹}{\ensuremath{^{1}}}
\sloppy
\setlength{\emergencystretch}{3em}
\hypersetup{colorlinks=true, linkcolor=blue!50!black, urlcolor=blue!50!black}
\definecolor{keyblue}{RGB}{19,41,75}
\setlist[itemize]{leftmargin=1.4em, itemsep=0.25em, topsep=0.35em}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.55em}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newcommand{\key}[1]{\textcolor{keyblue}{\textbf{#1}}}
\newcommand{\lbl}[1]{\needspace{5\baselineskip}\textbf{#1}}
\title{%s\\[0.8em]\large Presentation Notes}
\author{Andrew Walther}
\date{December 7, 2026}
\begin{document}
\maketitle
"""


def question_items(lines):
    """Turn '- **Question: topic.** answer' bullets (and wrapped continuations) into items."""
    items, cur = [], None
    for raw in lines:
        s = raw.strip()
        m = re.match(r"-?\s*\*\*Question: (.*?)\.?\*\*\s*(.*)$", s)
        if m:
            cur = [m.group(1), m.group(2)]
            items.append(cur)
        elif cur is not None and s and not s.startswith("- "):
            cur[1] += " " + s
        elif s.startswith("- ") and not s.startswith("- **Question"):
            items.append(["", s[2:]])
            cur = items[-1]
    out = []
    for topic, ans in items:
        head = f"\\key{{{inline(topic[0].upper() + topic[1:])}.}} " if topic else ""
        out.append(f"\\item {head}{inline(ans)}")
    return out


def slide_block(s, tex, numbered=True):
    n = s["idx"] + 1
    title = inline(re.sub(r"^Backup\s*(&middot;|·)\s*", "", re.sub(r"\s*\{.*\}\s*$", "", s["title"] or s["menu"])))
    tex.append("\\needspace{9\\baselineskip}")
    label = f"Slide {n}" if numbered else f"Backup {n}"
    tex.append(f"\\subsection*{{{label}: {title}}}")
    if s["min"] is not None:
        tex.append(f"\\textit{{Planned time: {s['min']:g} min (running {s['run']:g}).}}\n")
    if n in cc.GUIDE:
        tex.append("\\lbl{On the slide.} " + inline(cc.GUIDE[n]) + "\n")
    script = re.sub(r"<!--.*?-->", "", "\n".join(s["notes"]), flags=re.S)
    spoken, asked = nv.split_asked(script)
    if numbered and spoken.strip():
        tex.append("\\lbl{Script.}\n" + md2tex(spoken.strip()) + "\n")
    elif spoken.strip():
        tex.append("\\lbl{Notes.}\n" + md2tex(spoken.strip()) + "\n")
    qs = question_items(asked.split("\n"))
    if qs:
        tex.append("\\lbl{Likely questions.}\n\\begin{itemize}\n" + "\n".join(qs) + "\n\\end{itemize}\n")


def main():
    use_rendered_notes()
    slides = nv.parse_slides()
    main_s = [s for s in slides if not s["backup"] and s["min"] is not None]  # skips the backup divider
    back_s = [s for s in slides if s["backup"]]
    tex = [PREAMBLE % cc.TITLE]
    tex.append(cc.INTRO + "\n")
    tex.append("\\section*{Executive Summary}\n" + md2tex(cc.SUMMARY) + "\n")
    tex.append("\\section*{Slides}\n")
    for s in main_s:
        slide_block(s, tex)
    if back_s:
        tex.append("\\section*{Backup Slides}\n")
        tex.append("\\noindent The backup slides are not part of the planned time. Each note starts "
                   "with the question the slide answers.\n")
        for s in back_s:
            slide_block(s, tex, numbered=False)
    tex.append("\\section*{Questions Beyond the Slides}\n\\begin{itemize}")
    for q, a in cc.CROSS:
        tex.append(f"\\item \\key{{{inline(q)}}} {inline(a)}")
    tex.append("\\end{itemize}\n")
    tex.append("\\section*{Glossary}\n\\begin{itemize}")
    for t, d in cc.GLOSSARY:
        tex.append(f"\\item \\key{{{inline(t)}.}} {inline(d)}")
    tex.append("\\end{itemize}\n")
    tex.append("\\section*{Number Sources}\n\\begin{itemize}")
    for num, where, src in cc.SOURCES:
        tex.append(f"\\item {inline(num)} ({inline(where)}). \\textit{{Source:}} {inline(src)}")
    tex.append("\\end{itemize}\n\\end{document}\n")
    OUT_TEX.write_text("\n".join(tex))
    print(f"Wrote {OUT_TEX}")
    for _ in range(2):
        r = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", OUT_TEX.name],
                           cwd=OUT_TEX.parent, capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stdout[-2500:])
            raise SystemExit("xelatex failed")
    print("Wrote", OUT_TEX.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
