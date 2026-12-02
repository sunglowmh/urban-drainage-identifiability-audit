# -*- coding: utf-8 -*-
"""B8b (editorial round): datum 臂判别三臂 —— 推断层重算, 零新模拟
背景: p5_b8 站内置换安慰剂显示翻转消失并非配对特异 (E0 中位 R_j 0.870->0.979, 真臂 0.990),
      需要厘清 operative 量并排除网格离散化伪影.
P2 符号翻转臂: O' = O + d_i (反向移除, 恶化系统误差) —— 检验方向特异性.
P3 共模移除臂: O' = O − median(d) (全站同一常数) —— 检验单一共模常数是否足够.
P4 全局网格重评: 6 个翻转格 E0 在 41³ 全局不收缩网格上重评真校正臂 —— 排除
   "校正后质量落在原臂粗网格区间导致方差低估/R_j 高估" 的离散化伪影.
产出: output/p2/gate10/datum_discrimination_arms.csv + _summary.json
"""
import json
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2")
from p2i_gate9_lib import G9, EVENTS, MODELS, load_bundle, event_ll
from p2_posterior_matrixA import posterior_diag, PRIOR_LO, PRIOR_HI
from p3_ra8_datum_arm import datum_offsets

G10 = "output/p2/gate10"
N_GLOBAL = 41
FLIPS = [("ev01", "n1"), ("ev02", "n1"), ("ev03", "n1"),
         ("ev04", "n1"), ("ev05", "n2"), ("ev06", "n1")]


def ident(d):
    return bool(d["R_j"] >= 0.5 and d["info_nats"] >= 0.1)


def shifted_bundle(eid, mode):
    b = load_bundle(eid)
    offs = datum_offsets(eid, b)
    fin = np.where(np.isfinite(offs))[0]
    O2 = b["O"].copy()
    if mode == "signflip":
        for i in fin:
            O2[i] = O2[i] + offs[i]          # 反向: 加回偏移 (双倍系统误差)
    elif mode == "common":
        dm = float(np.nanmedian(offs[fin])) if len(fin) else 0.0
        for i in fin:
            O2[i] = O2[i] - dm               # 全站同一共模常数
    b2 = dict(b)
    b2["O"] = O2
    return b2


def run_p23(args):
    eid, model, mode = args
    b2 = shifted_bundle(eid, mode)
    z = np.load(os.path.join(G9, f"full_{eid}_{model}.npz"))
    grid, si = z["grid"], np.arange(b2["n_st"])
    ll = event_ll(b2, model, grid, si)
    d1, _, _, _ = posterior_diag(ll, grid)
    d0, _, _, _ = posterior_diag(z["ll"], grid)
    return {"arm": mode, "event": eid, "model": model,
            "Rj_orig": [round(d["R_j"], 4) for d in d0],
            "Rj_arm": [round(d["R_j"], 4) for d in d1],
            "ident_arm": [ident(d) for d in d1]}


def run_p4(args):
    eid, model = args
    b2 = shifted_bundle(eid, "true")
    g1 = [np.linspace(PRIOR_LO, PRIOR_HI, N_GLOBAL) for _ in range(3)]
    grid_g = np.stack(np.meshgrid(*g1, indexing="ij"), -1).reshape(-1, 3)
    si = np.arange(b2["n_st"])
    ll_g = event_ll(b2, model, grid_g, si)
    d_g, _, _, _ = posterior_diag(ll_g, grid_g)
    z = np.load(os.path.join(G9, f"full_{eid}_{model}.npz"))
    d_z, _, _, _ = posterior_diag(z["ll"], z["grid"])
    return {"arm": "globalgrid_truecorr", "event": eid, "model": model,
            "Rj_orig": [round(d["R_j"], 4) for d in d_z],
            "Rj_arm": [round(d["R_j"], 4) for d in d_g],
            "ident_arm": [ident(d) for d in d_g],
            "n_nodes": int(len(grid_g))}


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(G10, exist_ok=True)
    rows = []
    jobs = [(e, m, mode) for mode in ("signflip", "common") for e in EVENTS for m in MODELS]
    with ProcessPoolExecutor(max_workers=11) as ex:
        for r in ex.map(run_p23, jobs):
            rows.append(r)
            print(f"done {r['arm']} {r['event']}/{r['model']}", flush=True)
    with ProcessPoolExecutor(max_workers=6) as ex:
        for r in ex.map(run_p4, [(e, "E0") for e, _ in FLIPS]):
            rows.append(r)
            print(f"done global {r['event']}/E0: Rj {r['Rj_arm']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(G10, "datum_discrimination_arms.csv"), index=False)
    print("saved", len(df), "rows")
