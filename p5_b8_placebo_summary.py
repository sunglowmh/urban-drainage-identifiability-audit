# -*- coding: utf-8 -*-
"""B8 汇总补算: 从已落盘的 datum_placebo_grading.csv 重算汇总 (B7 同款解析教训)."""
import json
import re
import numpy as np
import pandas as pd

G10 = "output/p2/gate10"


def pvec(s):
    import ast
    clean = str(s).replace("np.float64", "").replace("np.bool_", "")
    return ast.literal_eval(clean)


df = pd.read_csv(G10 + "/datum_placebo_grading.csv")
flips = [("ev01", "n1"), ("ev02", "n1"), ("ev03", "n1"),
         ("ev04", "n1"), ("ev05", "n2"), ("ev06", "n1")]
pidx = {"n1": 0, "n2": 1, "n3": 2}

flip_rows = []
for ev, p in flips:
    row = df[(df.event == ev) & (df.model == "E0")].iloc[0]
    o = pvec(row.Rj_orig)[pidx[p]]
    pm = pvec(row.Rj_placebo_median)[pidx[p]]
    per_draw = [d[pidx[p]] for d in pvec(row.Rj_placebo_draws)]
    fr = round(float(np.mean(np.array(per_draw) >= 0.5)), 2)
    flip_rows.append({"cell": f"{ev}-{p}", "E0_Rj_orig": round(o, 3),
                      "E0_Rj_placebo_median": round(pm, 3), "E0_placebo_pass_frac": fr})
    print(f"{ev}-{p}: orig {o:+.3f} -> placebo {pm:+.3f} | placebo pass frac {fr:.2f}")

per_struct = {}
for m in ("E0", "E1", "E2"):
    sub = df[df.model == m]
    o = np.concatenate([pvec(x) for x in sub.Rj_orig])
    pm = np.concatenate([pvec(x) for x in sub.Rj_placebo_median])
    per_struct[m] = {"median_Rj_orig": round(float(np.median(o)), 3),
                     "median_Rj_placebo": round(float(np.median(pm)), 3),
                     "frac_up": round(float((pm > o).mean()), 2),
                     "frac_down": round(float((pm < o).mean()), 2)}
    print(m, per_struct[m])

changes = []
draws_all = {i: pvec(row.ident_placebo_per_draw) for i, row in df.iterrows()}
orig_all = {i: pvec(row.ident_orig) for i, row in df.iterrows()}
for k in range(10):
    nch = sum(1 for i in orig_all if [bool(x) for x in orig_all[i]] != [bool(x) for x in draws_all[i][k]])
    changes.append(int(nch))
print("grading label changes orig->placebo per draw:", changes)

summary = {
    "purpose": "B8: magnitude-matched placebo for the datum-offset correction arm - "
               "offsets shuffled across stations within each event (marginal magnitude "
               "distribution preserved exactly, station pairing broken); 10 draws, "
               "seeds 20261202 + ev_idx*100 + k; inference-layer recomputation on the "
               "archived final grids, zero new simulations; s2 re-anchored by the same "
               "rule, phi and QC unchanged (isomorphic to p3_ra8_datum_arm.py). "
               "Summary recomputed post hoc from the archived per-case CSV after an "
               "np.float64 string-parsing fault in the original summary step (all 330 "
               "placebo inversions completed and archived before the fault).",
    "n_draws": 10,
    "registered_flip_cells_under_placebo": flip_rows,
    "per_structure_Rj": per_struct,
    "grading_label_changes_orig_to_placebo_per_draw": changes,
    "flip_cells_pass_frac_placebo": round(float(np.mean([r["E0_placebo_pass_frac"] for r in flip_rows])), 2),
}
json.dump(summary, open(G10 + "/datum_placebo_summary.json", "w"), indent=1)
print("summary written")
