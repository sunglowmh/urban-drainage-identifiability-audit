# -*- coding: utf-8 -*-
"""Regression probe suite for the S-C2..S-C7 structural round (HP manuscript).
Checks: placeholders, section numbering, cross-references, figure/table refs,
key-number consistency, SI note references, S10.10/S10.9 presence, datum-arm
numbers. Exit code 0 iff all probes pass."""
import re, sys, io

MS = io.open(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\99_full_draft_serra.md", encoding="utf-8").read()
SI = io.open(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\00_supplementary_notes.md", encoding="utf-8").read()

fails, warns = [], []
def check(name, cond, detail=""):
    if cond: print("PASS  " + name)
    else:
        print("FAIL  " + name + ("  | " + detail if detail else ""))
        fails.append(name)

# 1. no placeholders
check("no PENDING/placeholder markers",
      not re.search(r"PENDING|TBD|PLACEHOLDER|XXCHECK", MS + SI))

# 2. top-level sections 1..6 present in order
tops = re.findall(r"^## (\d+)\. ", MS, re.M)
check("top-level sections 1-6", tops == ["1","2","3","4","5","6"], str(tops))

# 3. subsection numbering continuity per parent
subs = re.findall(r"^### (\d+\.\d+) ", MS, re.M)
ok = True; detail=[]
for i in range(1, len(subs)):
    p, c = subs[i-1].split("."), subs[i].split(".")
    if p[0] == c[0] and int(c[1]) != int(p[1]) + 1:
        ok = False; detail.append(subs[i-1] + "->" + subs[i])
    elif p[0] != c[0] and c[0] != str(int(p[0]) + 1):
        ok = False; detail.append(subs[i-1] + "->" + subs[i])
check("subsection numbering continuous", ok, "; ".join(detail))
print("  subsections: " + ", ".join(subs))

# 4. all internal section cross-references resolve
secset = set(subs) | set(tops)
refs = set(re.findall(r"§(\d+\.\d+)", MS))
missing = sorted(r for r in refs if r not in secset)
check("all §x.y cross-references resolve", not missing, str(missing))

# 5. Supplementary Note references resolve (S\d+(\.\d+)?)
sn_refs = set(re.findall(r"S(\d+(?:\.\d+)?)", MS)) - {"0", "0022"}
sn_defs = set(re.findall(r"^###? S(\d+(?:\.\d+)?)", SI, re.M)) | set(re.findall(r"^## Supplementary Note S(\d+)", SI, re.M))
missing_sn = sorted(r for r in sn_refs if r not in sn_defs)
check("all Supplementary Note refs resolve", not missing_sn, str(missing_sn))

# 6. figure files referenced exist
import os
figs = re.findall(r"!\[\]\((figures/[^)]+)\)", MS) or re.findall(r"!\[[^\]]*\]\((figures/[^)]+)\)", MS)
miss_f = [f for f in figs if not os.path.exists(os.path.join(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript", f))]
check("all figure files exist", not miss_f, str(miss_f))

# 7. Table numbering: Table 1..5 referenced and captioned
tabs_ref = set(re.findall(r"Table (\d)", MS))
tabs_cap = set(re.findall(r"^\*\*Table (\d)[.:*]", MS, re.M)) | set(re.findall(r"^Table (\d)", MS, re.M))
check("tables 1-5 captioned", tabs_cap >= {"1","2","3","4","5"}, str(sorted(tabs_cap)))
missing_tr = sorted(t for t in tabs_ref if t not in tabs_cap)
check("all referenced tables captioned", not missing_tr, str(missing_tr))

# 8. datum-arm key numbers present and consistent
for pat, label in [
    (r"68\.3%", "68.3% drift (original)"),
    (r"39\.0%", "39.0% drift (fresh-grid correction)"),
    (r"85% of ten archived-grid draws", "placebo 85%/10 draws"),
    (r"fifteen of eighteen flip-cell draws", "fresh placebo 15/18"),
    (r"32 of 33 units \(ev05", "common-mode 32/33"),
    (r"68\.3% → 64\.2%", "common-mode drift 64.2%"),
    (r"0\.870 → 0\.766", "sign-flip E0 median"),
    (r"14 of 33 units", "sign-flip 14 fails"),
    (r"0\.970 → 0\.971", "sign-flip E2 unchanged"),
]:
    check("MS has " + label, re.search(pat, MS) is not None)

# 9. stale 53.9 only in explanatory contexts
ctx53 = [MS[max(0,m.start()-120):m.start()+120] for m in re.finditer(r"53\.9", MS)]
check("53.9 appears <=1 time in MS with archived-grid context",
      len(ctx53) <= 1 and all("archived" in c for c in ctx53),
      str([c[-60:] for c in ctx53]))

# 10. S10.10 exists with all five arms
check("SI has S10.10 heading", re.search(r"^### S10\.10 ", SI, re.M) is not None)
for kw in ["Grid-resolution check", "Magnitude-matched placebo", "Common-mode arm",
           "Sign-flip arm", "Interpretation and limitations"]:
    check("S10.10 has " + kw, kw in SI)

# 11. S10.9 / Table S5 present
check("SI has S10.9 heading", re.search(r"^### S10\.9 ", SI, re.M) is not None)
check("SI has Table S5", "Table S5" in SI)
check("MS points I_j to S10.9", "S10.9" in MS and "Table S5" in MS)

# 12. Eq. (4) in §3.8
check("Eq. (4) datum offset in MS", r"\tag{4}" in MS)

# 13. §3.8 and §4.5/§4.6 headings exist
for h in ["### 3.8 ", "### 4.5 ", "### 4.6 "]:
    check("MS has heading " + h.strip(), h in MS)

# 14. abstract + contributions carry common-mode attribution
abs_block = MS[:MS.find("## 1.")] if "## 1." in MS else MS[:6000]
check("abstract mentions common-mode", "common-mode" in abs_block)
contrib_block = MS[MS.find("contribution"):MS.find("## 2.")] if "contribution" in MS else MS[:8000]
check("contributions mention common-mode arms", "sign-flip" in MS.split("## 2.")[0])

# 15. no 'vanish after per-station datum-offset correction' without attribution in abstract
check("abstract attribution sentence present",
      "network-level common-mode offset component" in abs_block)

# 16. conclusion 1 carries full triplet
conc = MS[MS.find("## 6."):]
check("conclusion has placebo+common+sign-flip",
      all(k in conc for k in ["placebo", "common-mode", "sign-flip", "39.0%"]))

# 17. Table 5 datum row updated
m = re.search(r"\| Datum-offset correction arm[^\n]*\n", MS)
check("Table 5 datum row has 39.0%", bool(m) and "39.0%" in m.group(0), m.group(0) if m else "")

# 18. SI/MS line-count sanity and backup files exist
import glob as g
check("MS backup exists", len(g.glob(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\99_full_draft_serra.md.bak_sc")) == 1)
check("SI backup exists", len(g.glob(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\00_supplementary_notes.md.bak_sc")) == 1)

print()
print("TOTAL FAILS:", len(fails))
sys.exit(1 if fails else 0)
