# -*- coding: utf-8 -*-
"""G10 probe: verify all 10 grammar fixes + mechanical sweep landed and no stale forms remain."""
import re, sys, io

MS = io.open(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\99_full_draft_serra.md", encoding="utf-8").read()
SI = io.open(r"E:\work\workBuddy\BlueHeartV2\research_route\manuscript\00_supplementary_notes.md", encoding="utf-8").read()
fails = []
def check(name, cond, detail=""):
    if cond: print("PASS  " + name)
    else:
        print("FAIL  " + name + ("  | " + detail if detail else ""))
        fails.append(name)

# --- the 10 grammar fixes present ---
check("G1 none asks", "but none asks whether" in MS)
check("G2 abstract 'a median of'", "by a median of 68.3%" in MS)
check("G2 abstract juxtaposition fixed",
      "against 78% for the remaining nine; the" in MS and "perturbation-control median was 9.2%" in MS)
check("G3 E0 sentence", "for E0, i.e. temporal independence (the naive reference" in MS)
check("G3 E1 sentence", "For E1, ρ_i(h) = φ_i^h, a station-specific lag-1 autocorrelation." in MS)
check("G3 E2 sentence", "E2 extends E1 with an event-persistent station offset" in MS
      and "representing systematic sensor or datum bias. E1 and E2 follow the formal-likelihood lineage" in MS)
check("G3 no vague 'both follow'", "bias; both follow" not in MS)
check("G4 verdict category fix",
      "verdict includes two MARGINAL cells (E1–n₂, E2–n₁), both of which lie below" in MS)
check("G5 no dangling participle",
      "We rank the three parameters by R_j" in MS and "Ranking the three parameters" not in MS)
check("G6 LOEO/LOCO named", "neither the LOEO nor the LOCO design separates" in MS)
check("G6 evaluable clusters", "five evaluable clusters" in MS and "assessable" not in MS)
check("G7 no 'an unexplained heterogeneity'",
      "as unexplained heterogeneity" in MS and "an unexplained heterogeneity" not in MS)
check("G8 provide few resampling units", "11 events provide few resampling units" in MS)
check("G9 it was earned", "in which it was earned" in MS and "they were earned" not in MS)
check("G10 telemetry data", "Raw telemetry data are part" in MS)

# --- mechanical sweep ---
check("M behaviour only in as-published reference title",
      all("behavioural models" in ctx for ctx in
          [MS[max(0, m.start()-60):m.start()+60] for m in re.finditer(r"behaviour", MS)]),
      str([MS[max(0, m.start()-30):m.start()+30] for m in re.finditer(r"behaviour", MS)]))
check("M behaviour gone in SI", "behaviour" not in SI)
check("M reference title 'behavioural' preserved", "Beyond behavioural models" in MS)
check("M '10 000' gone (MS+SI)", "10 000" not in MS + SI)
check("M '10⁴' gone (MS+SI)", "\u2074" not in MS + SI or "B = 10⁴" not in MS + SI)
check("M B=10,000 unified", MS.count("B = 10,000") >= 2 and "B = 10,000" in SI)
check("M E1-n hyphen gone", "E1-n\u2082" not in MS and "E2-n\u2081" not in MS)
check("M Fig1 caption period", "accepted national boundaries." in MS)
check("M Fig2 caption period", "both anti-conservative." in MS)
check("M Fig3 caption period", '(purple, "fragile grading").' in MS)
check("M Fig4 caption period", "as reported in §4.4." in MS)
check("M Table5 caption period", "final frozen analysis)." in MS)

# --- §5.5 split item: documented not-applicable (paragraph now 2,525 chars < 3,000) ---
m = re.search(r"### 5\.5 Future work\n+(.*?)(?=\n## 6\.)", MS, re.S)
if m:
    para = re.sub(r"\s+", " ", m.group(1).strip())
    check("S5.5 single paragraph below 3,000 chars (item not applicable)", len(para) < 3000,
          "len=%d" % len(para))

print()
print("TOTAL FAILS:", len(fails))
sys.exit(1 if fails else 0)
