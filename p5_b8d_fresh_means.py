# -*- coding: utf-8 -*-
"""B8d (editorial round): fresh-grid 校正臂均值/漂移 + fresh-grid 共模臂
背景: p5_b8c 记录了 R_j/ident 但未存后验均值 → 需重跑校正臂记录 mean 以计算
      fresh-grid 校正臂的 cross-structure drift 中位数 (§4.5 的 53.9% 需要换口径).
      同时以 fresh grid 重评共模移除臂 (存档网格版本受网格充分性质疑).
产出: output/p2/gate10/datum_fresh_means.csv + datum_fresh_drift_summary.json
"""
import json
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2")
from p2i_gate9_lib import G9, EVENTS, MODELS, load_bundle
from p2b_realdata_v3 import invert_real, ident_flags
from p3_ra8_datum_arm import datum_offsets

G10 = "output/p2/gate10"
PRIOR_W = 0.022 - 0.009


def run_one(args):
    eid, model, mode = args
    b = load_bundle(eid)
    offs = datum_offsets(eid, b)
    fin = np.where(np.isfinite(offs))[0]
    O2 = b["O"].copy()
    if mode == "true":
        for i in fin:
            O2[i] = O2[i] - offs[i]
    elif mode == "common":
        dm = float(np.nanmedian(offs[fin])) if len(fin) else 0.0
        for i in fin:
            O2[i] = O2[i] - dm
    r = invert_real(model, O2, np.arange(b["n_st"]), b["M"], b["W"], b["phi"],
                    b["gps"], b["Vt"], b["Zmean"], b["Ys"], b["Ym"],
                    b["n_pc"], b["T"], b["n_st"], b["xlim"])
    return {"mode": mode, "event": eid, "model": model,
            "R_j": [round(x, 4) for x in r["R_j"]],
            "mean": [round(x, 6) for x in r["mean"]],
            "ident": ident_flags(r)}


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(e, m, mode) for mode in ("true", "common") for e in EVENTS for m in MODELS]
    rows = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for r in ex.map(run_one, jobs):
            rows.append(r)
            print(f"done {r['mode']} {r['event']}/{r['model']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(G10, "datum_fresh_means.csv"), index=False)

    def pv(x):
        import ast
        return ast.literal_eval(str(x).replace("np.float64", ""))

    out = {}
    for mode in ("true", "common"):
        sub = df[df["mode"] == mode]
        drifts = []
        for e in EVENTS:
            s = sub[sub.event == e]
            means = {m: pv(s[s.model == m].iloc[0]["mean"]) for m in MODELS}
            for j in range(3):
                rng = max(means[m][j] for m in MODELS) - min(means[m][j] for m in MODELS)
                drifts.append(rng / PRIOR_W)
        out[f"median_drift_frac_prior_width_{mode}"] = round(float(np.median(drifts)) * 100, 1)
        # 判级变化: 与存档原臂判级比较
        orig_ident = {}
        import ast as _a
        dg = pd.read_csv(os.path.join(G10, "datum_arm_freshgrid.csv"))
        for _, row in dg.iterrows():
            orig_ident[(row.event, row.model)] = pv(row.ident_orig_fresh)
        nch = sum(1 for _, r in sub.iterrows()
                  if list(orig_ident[(r.event, r.model)]) != list(pv(r.ident)))
        out[f"n_grading_changes_orig_to_{mode}_fresh"] = int(nch)
        out[f"n_cells_all_pass_{mode}_fresh"] = int(sum(1 for _, r in sub.iterrows() if all(pv(r.ident))))
    json.dump(out, open(os.path.join(G10, "datum_fresh_drift_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
