# -*- coding: utf-8 -*-
"""B8e (editorial round): 符号翻转臂 fresh-grid 重评 (与 p5_b8b 的存档网格版对照).
O' = O + d_i (反向移除, 倍增系统误差). 预期: 翻转保留, R_j 下降.
产出: output/p2/gate10/datum_signflip_fresh.csv + _summary.json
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


def run_one(args):
    eid, model = args
    b = load_bundle(eid)
    offs = datum_offsets(eid, b)
    fin = np.where(np.isfinite(offs))[0]
    O2 = b["O"].copy()
    for i in fin:
        O2[i] = O2[i] + offs[i]
    r = invert_real(model, O2, np.arange(b["n_st"]), b["M"], b["W"], b["phi"],
                    b["gps"], b["Vt"], b["Zmean"], b["Ys"], b["Ym"],
                    b["n_pc"], b["T"], b["n_st"], b["xlim"])
    return {"event": eid, "model": model,
            "R_j": [round(x, 4) for x in r["R_j"]], "ident": ident_flags(r)}


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    rows = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for r in ex.map(run_one, [(e, m) for e in EVENTS for m in MODELS]):
            rows.append(r)
            print(f"done {r['event']}/{r['model']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(G10, "datum_signflip_fresh.csv"), index=False)
    import ast
    def pv(s):
        return ast.literal_eval(str(s).replace("np.float64", "").replace("np.bool_", ""))
    out = {}
    for m in MODELS:
        sub = df[df.model == m]
        vals = np.concatenate([pv(x) for x in sub.R_j])
        out[m] = {"median_Rj_signflip_fresh": round(float(np.median(vals)), 3)}
    flips = [("ev01", 0), ("ev02", 0), ("ev03", 0), ("ev04", 0), ("ev05", 1), ("ev06", 0)]
    fl = []
    for ev, j in flips:
        row = df[(df.event == ev) & (df.model == "E0")].iloc[0]
        fl.append({"cell": f"{ev}-n{j+1}", "E0_Rj_signflip_fresh": pv(row.R_j)[j],
                   "pass": bool(pv(row.ident)[j])})
    out["flip_cells_E0"] = fl
    out["n_flip_cells_still_fail"] = int(sum(1 for x in fl if not x["pass"]))
    json.dump(out, open(os.path.join(G10, "datum_signflip_fresh_summary.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
