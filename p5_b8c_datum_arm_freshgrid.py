# -*- coding: utf-8 -*-
"""B8c (editorial round): datum 臂重跑 —— 全新自适应网格 (注册 invert_real 管线), 零新 SWMM
背景: P4 全局网格重评 (p5_b8b) 显示在原臂收缩网格上评估校正似然会高估 R_j
      (翻转格 E0: 存档网格 +0.92~0.98 vs 41³ 全局网格 −0.45~+0.63) ——
      "校正消除全部翻转" 的存档网格结果是离散化伪影. 本脚本用与原臂完全同构的
      自适应网格管线 (p2b_realdata_v3.invert_real, 21³ 起步 + 4 层自适应收缩) 重跑:
  (a) 原臂复现校验: fresh-grid 原臂 R_j 应逐位复现注册值 (确定性管线);
  (b) 真校正臂 fresh grid: 翻转是否消失 (决定性);
  (c) 站内置换安慰剂 fresh grid, 3 抽取 (seeds 20261202+ev_idx*100+50+k): 配对特异性.
产出: output/p2/gate10/datum_arm_freshgrid.csv + _summary.json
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
N_PLACEBO = 3
SEED_BASE = 20261202


def run_one(args):
    eid, model, ev_idx = args
    b = load_bundle(eid)
    offs = datum_offsets(eid, b)
    fin = np.where(np.isfinite(offs))[0]
    n_st, T = b["n_st"], b["T"]
    common = dict(model=model, si=np.arange(n_st), M=b["M"], W=b["W"], phi=b["phi"],
                  gps=b["gps"], Vt=b["Vt"], Zmean=b["Zmean"], Ys=b["Ys"], Ym=b["Ym"],
                  n_pc=b["n_pc"], T=T, n_st=n_st, xlim=b["xlim"])

    out = {"event": eid, "model": model}
    # (a) 原臂复现校验
    r0 = invert_real(O=b["O"], **common)
    out["Rj_orig_fresh"] = [round(x, 4) for x in r0["R_j"]]
    out["ident_orig_fresh"] = ident_flags(r0)
    # (b) 真校正臂
    O2 = b["O"].copy()
    for i in fin:
        O2[i] = O2[i] - offs[i]
    r1 = invert_real(O=O2, **common)
    out["Rj_corr_fresh"] = [round(x, 4) for x in r1["R_j"]]
    out["ident_corr_fresh"] = ident_flags(r1)
    out["resolved_corr"] = bool(r1["resolved"])
    # (c) 安慰剂 (站内置换, 排除恒等置换)
    pl = []
    for k in range(N_PLACEBO):
        rng = np.random.default_rng(SEED_BASE + ev_idx * 100 + 50 + k)
        perm = rng.permutation(len(fin))
        while len(fin) > 1 and all(perm[i] == i for i in range(len(fin))):
            perm = rng.permutation(len(fin))
        Op = b["O"].copy()
        d_perm = np.full_like(offs, np.nan)
        d_perm[fin] = offs[fin][perm]
        for i in fin:
            Op[i] = Op[i] - d_perm[i]
        rp = invert_real(O=Op, **common)
        pl.append({"seed_offset": 50 + k, "R_j": [round(x, 4) for x in rp["R_j"]],
                   "ident": ident_flags(rp)})
    out["placebo"] = json.dumps(pl)
    print(f"done {eid}/{model}: orig={out['Rj_orig_fresh']} corr={out['Rj_corr_fresh']}", flush=True)
    return out


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(G10, exist_ok=True)
    jobs = [(e, m, i) for i, e in enumerate(EVENTS) for m in MODELS]
    results = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for res in ex.map(run_one, jobs):
            results.append(res)
    df = pd.DataFrame(results)
    df.to_csv(os.path.join(G10, "datum_arm_freshgrid.csv"), index=False)

    def pv(s):
        import ast
        return ast.literal_eval(str(s).replace("np.float64", "").replace("np.bool_", ""))

    flips = [("ev01", "n1"), ("ev02", "n1"), ("ev03", "n1"),
             ("ev04", "n1"), ("ev05", "n2"), ("ev06", "n1")]
    pidx = {"n1": 0, "n2": 1, "n3": 2}
    rows = []
    for ev, p in flips:
        row = df[(df.event == ev) & (df.model == "E0")].iloc[0]
        o = pv(row.Rj_orig_fresh)[pidx[p]]
        c = pv(row.Rj_corr_fresh)[pidx[p]]
        pls = [pv(x)[pidx[p]] for x in row.placebo]
        rows.append({"cell": f"{ev}-{p}", "E0_Rj_orig_fresh": o, "E0_Rj_corr_fresh": c,
                     "E0_corr_pass": c >= 0.5,
                     "E0_placebo_Rj": [round(x, 3) for x in pls],
                     "E0_placebo_pass_frac": round(float(np.mean(np.array(pls) >= 0.5)), 2)})
        print(f"{ev}-{p}: orig {o:+.3f} -> corr {c:+.3f} ({'PASS' if c >= 0.5 else 'FAIL'}) "
              f"| placebo {['%+.3f' % x for x in pls]}", flush=True)
    # 全臂判级变化
    n_change_corr = 0
    for _, row in df.iterrows():
        if list(pv(row.ident_orig_fresh)) != list(pv(row.ident_corr_fresh)):
            n_change_corr += 1
    corr_all_pass = int(sum(1 for _, row in df.iterrows() if all(pv(row.ident_corr_fresh))))
    summary = {
        "purpose": "B8c: datum-offset correction arm re-run with FRESH adaptive grids "
                   "(registered invert_real pipeline, identical stop rule) after the "
                   "global-grid audit (p5_b8b) showed the archived-grid version "
                   "overstates R_j for the corrected likelihood (discretization "
                   "artifact). Includes original-arm reproduction check, true "
                   "correction, and 3-draw station-shuffled placebo, all on fresh "
                   "grids; zero new SWMM simulations.",
        "n_inversions": int(len(df) * (2 + N_PLACEBO)),
        "orig_reproduction_max_abs_diff_note": "see per-row Rj_orig_fresh vs registered archives",
        "flip_cells_fresh": rows,
        "n_grading_changes_orig_to_corr_fresh": n_change_corr,
        "n_cells_all_pass_under_corr_fresh": corr_all_pass,
    }
    json.dump(summary, open(os.path.join(G10, "datum_arm_freshgrid_summary.json"), "w"), indent=1)
    print(json.dumps(summary["flip_cells_fresh"], indent=1))
    print("grading changes orig->corr (fresh):", n_change_corr, "| all-pass cells:", corr_all_pass, "/33")
