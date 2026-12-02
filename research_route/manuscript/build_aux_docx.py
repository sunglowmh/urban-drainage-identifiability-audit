"""Rebuild auxiliary submission docx files (cover letter / graphical abstract /
novelty statement) from their markdown sources, reusing the existing docx as a
style template. Keeps md as the single source of truth.

Usage: python build_aux_docx.py   (run from manuscript directory)
"""
import copy
import io
import re
import sys

import docx
from docx.shared import Inches, Pt

DOCS = [
    ("cover_letter_HP.md", "submission_package/cover_letter_HP.docx"),
    ("graphicalabstract_HP.md", "submission_package/graphicalabstract_HP.docx"),
    ("graphicalabstract_text_HP.md", "submission_package/GraphicalAbstract_text_HP.docx"),
    ("submission_package/novelty_statement_HP.md",
     "submission_package/novelty_statement_HP.docx"),
]

INLINE = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*)")


def add_runs(par, text):
    """Add runs to paragraph, honoring **bold** and *italic* inline markers."""
    pos = 0
    for m in INLINE.finditer(text):
        if m.start() > pos:
            par.add_run(text[pos:m.start()])
        tok = m.group(0)
        if tok.startswith("**"):
            r = par.add_run(tok[2:-2])
            r.bold = True
        else:
            r = par.add_run(tok[1:-1])
            r.italic = True
        pos = m.end()
    if pos < len(text):
        par.add_run(text[pos:])


def rebuild(md_path, docx_path):
    # load existing docx as style template
    tpl = docx.Document(docx_path)
    # capture default font of existing Body Text runs (template-level)
    body_style = tpl.styles["Body Text"]

    lines = io.open(md_path, encoding="utf-8").read().splitlines()
    # wipe all body content but keep styles/sectPr
    body = tpl.element.body
    for child in list(body):
        if child.tag.endswith("}sectPr"):
            continue
        body.remove(child)

    # merge wrapped lines into paragraphs (blank line = paragraph break)
    paras = []
    cur = []
    for raw in lines:
        if not raw.strip():
            if cur:
                paras.append(" ".join(s.strip() for s in cur))
                cur = []
            continue
        cur.append(raw)
    if cur:
        paras.append(" ".join(s.strip() for s in cur))

    first_para_done = False
    for line in paras:
        if not line.strip():
            continue
        m_img = re.match(r"!\[[^\]]*\]\(([^)]+)\)(?:\{width=([0-9.]+)in\})?", line)
        if m_img:
            path, w = m_img.group(1), m_img.group(2)
            tpl.add_picture(path, width=Inches(float(w) if w else 6.3))
            continue
        if line.startswith("# "):
            p = tpl.add_paragraph(style="Heading 1")
            p.add_run(line[2:].strip())
        elif line.startswith("## "):
            p = tpl.add_paragraph(style="Heading 2")
            p.add_run(line[3:].strip())
        elif line.startswith("**") and line.rstrip().endswith("**") and line.count("**") == 2:
            # bold-only line (e.g. "**Authors:** ...") -> Body Text with bold run
            p = tpl.add_paragraph(style="Body Text" if first_para_done else "First Paragraph")
            r = p.add_run(line.strip("*"))
            r.bold = True
            first_para_done = True
        else:
            style = "First Paragraph" if not first_para_done else "Body Text"
            p = tpl.add_paragraph(style=style)
            add_runs(p, line)
            first_para_done = True

    tpl.save(docx_path)
    print("rebuilt", docx_path, "| paras:", len(tpl.paragraphs))


if __name__ == "__main__":
    for md, dx in DOCS:
        rebuild(md, dx)
