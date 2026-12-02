"""Compose the journal TOC graphical-abstract file:

one PDF page = the title "Graphical Abstract" + the figure, nothing else.

The figure itself is untouched (graphical_abstract.pdf, vector); a text-only
title page (matplotlib vector text, transparent background) is merged above it
with pypdf, keeping the whole file vector.

Output: submission_package/GraphicalAbstract_image_HP.pdf (overwrites) and a
PNG twin GraphicalAbstract_image_HP.png for visual inspection.

Usage: python build_ga_pdf.py   (run from manuscript directory)
"""
import io
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pypdf import PdfReader, PdfWriter, Transformation, PageObject

FIG_PDF = "figures/graphical_abstract.pdf"
FIG_PNG = "figures/graphical_abstract.png"
OUT_PDF = "submission_package/GraphicalAbstract_image_HP.pdf"
OUT_PNG = "submission_package/GraphicalAbstract_image_HP.png"
TITLE_H_IN = 0.62  # title strip height (inches)

plt.rcParams.update({
    "font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42,
})

# 1) title-only page (vector text, transparent background)
fig = plt.figure(figsize=(10.24, TITLE_H_IN))
fig.text(0.5, 0.52, "Graphical Abstract", fontsize=17, fontweight="bold",
         ha="center", va="center", color="#222222")
fig.savefig("submission_package/_ga_title_strip.pdf", transparent=True,
            bbox_inches=None)
plt.close(fig)

# 2) compose: title strip on top, figure below, single page
fig_page = PdfReader(FIG_PDF).pages[0]
tit_page = PdfReader("submission_package/_ga_title_strip.pdf").pages[0]
fw = float(fig_page.mediabox.width)    # 737.28 pt = 10.24 in
fh = float(fig_page.mediabox.height)   # 295.2 pt  = 4.10 in
tw = float(tit_page.mediabox.width)
th = float(tit_page.mediabox.height)

# normalize both to the same width so the horizontal centring holds
scale = fw / tw
page = PageObject.create_blank_page(width=fw, height=fh + th * scale)
page.merge_transformed_page(tit_page, Transformation().scale(scale).translate(0, fh))
page.merge_transformed_page(fig_page, Transformation().translate(0, 0))

writer = PdfWriter()
writer.add_page(page)
with open(OUT_PDF, "wb") as f:
    writer.write(f)

# 3) PNG twin for visual check (rasterize via matplotlib re-render is complex;
#    use pdftoppm if present, else keep the plain figure PNG as fallback)
import shutil
pp = shutil.which("pdftoppm") or shutil.which("magick")
if pp:
    subprocess.run([pp.split("/")[-1] if "pdftoppm" in pp else pp,
                    "-r", "200", OUT_PDF if "pdftoppm" in pp else OUT_PDF,
                    OUT_PNG.replace(".png", "")], check=False)
    print("rasterized with:", pp)
else:
    shutil.copyfile(FIG_PNG, OUT_PNG)
    print("no rasterizer found; PNG twin = plain figure PNG")

import os
os.remove("submission_package/_ga_title_strip.pdf")

# 4) verify
r = PdfReader(OUT_PDF)
p = r.pages[0]
txt = p.extract_text() or ""
print("pages:", len(r.pages), "| mediabox:", p.mediabox)
print("text layer:", repr(txt.strip()))
ok = ("Graphical Abstract" in txt
      and "Pre-registered identifiability audit" in txt   # figure's own labels
      and "Maohui" not in txt and "Tongji" not in txt
      and "Text description" not in txt)
print("TITLE-ONLY CHECK:", "PASS" if ok else "FAIL")
