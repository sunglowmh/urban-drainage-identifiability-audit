# -*- coding: utf-8 -*-
"""B8 (editorial round): datum-offset placebo arm —— 站内置换安慰剂, 推断层重算, 零新模拟
目的: 判别 datum 臂的翻转消失是"偏移特异性机制"还是"泛性常数移除/方差锐化效应".
设计: 对每个事件, 将真实 datum 偏移 d 在站间随机置换 (量值边际分布严格不变, 配对打乱),
      O' = O − d_perm 后在存档最终网格上重算三结构判级 (s² 锚点随安慰剂残差重定, 同规则),
      φ/QC 不变 (与 p3_ra8_datum_arm.py 完全同构). 10 个置换抽取, 固定种子.
预期读法: 若安慰剂下 6 个翻转格的 E0 R_j 仍 <0.5 (翻转保留) 而真偏移臂下全部转为 PASS,
      则翻转消失是偏移特异性的; 若安慰剂同样消除翻转, 则是泛性效应.
产出: output/p2/gate10/datum_placebo_grading.csv + datum_placebo_summary.json
"""
import json
import os
import re
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2")
from p2i_gate9_lib import G9, EVENTS, MODELS, load_bundle
from p2_posterior_matrixA import posterior_diag
from p3_ra8_datum_arm import datum_offsets

G10 = "output/p2/gate10"
N_DRAWS = 10
SEED_BASE = 20261202  # 记录于本头注释; 每事件×抽取: SEED_BASE + ev_idx*100 + k


def ident(d):
    return bool(d["R_j"] >= 0.5 and d["info_nats"] >= 0.1)


def run_one(args):
    eid, model, ev_idx = args
    b = load_bundle(eid)
    offs = datum_offsets(eid, b)
    fin = np.where(np.isfinite(offs))[0]
    z = np.load(os.path.join(G9, f"full_{eid}_{model}.npz"))
    grid = z["grid"]
    si = np.arange(b["n_st"])

    d0, _, _, _ = posterior_diag(z["ll"], grid)
    rj_orig = [round(d["R_j"], 4) for d in d0]
    id_orig = [ident(d) for d in d0]

    draws_rj, draws_id = [], []
    for k in range(N_DRAWS):
        rng = np.random.default_rng(SEED_BASE + ev_idx * 100 + k)
        perm = rng.permutation(len(fin))
        while len(fin) > 1 and all(perm[i] == i for i in range(len(fin))):
            perm = rng.permutation(len(fin))  # 排除恒等置换
        d_perm = np.full_like(offs, np.nan)
        d_perm[fin] = offs[fin][perm]  # 量值集合不变, 站间配对打乱
        b2 = dict(b)
        O2 = b["O"].copy()
        for i in fin:
            O2[i] = O2[i] - d_perm[i]
        b2["O"] = O2
        ll_p = event_ll_safe(b2, model, grid, si)
        d1, _, _, _ = posterior_diag(ll_p, grid)
        draws_rj.append([round(d["R_j"], 4) for d in d1])
        draws_id.append([ident(d) for d in d1])
    rj_med = list(np.median(np.array(draws_rj), axis=0))
    return {"event": eid, "model": model,
            "Rj_orig": rj_orig, "Rj_placebo_median": [round(float(x), 4) for x in rj_med],
            "Rj_placebo_draws": draws_rj,
            "ident_orig": id_orig,
            "ident_placebo_per_draw": draws_id}


def event_ll_safe(b2, model, grid, si):
    from p2i_gate9_lib import event_ll
    return event_ll(b2, model, grid, si)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    os.makedirs(G10, exist_ok=True)
    jobs = [(e, m, i) for i, e in enumerate(EVENTS) for m in MODELS]
    results = []
    with ProcessPoolExecutor(max_workers=11) as ex:
        for res in ex.map(run_one, jobs):
            results.append(res)
            flips_kept = None
            print(f"done {res['event']}/{res['model']}", flush=True)
    df = pd.DataFrame(results)
    df.to_csv(os.path.join(G10, "datum_placebo_grading.csv"), index=False)

    # 汇总
    def pvec(s):
        s = re.sub(r"np\.float64\(|np\.bool_\(|[\[\]]", "", str(s))
        return [float(x) for x in s.split(",") if x.strip()]

    flips = [("ev01", "n1"), ("ev02", "n1"), ("ev03", "n1"),
             ("ev04", "n1"), ("ev05", "n2"), ("ev06", "n1")]
    pidx = {"n1": 0, "n2": 1, "n3": 2}
    flip_rows = []
    for ev, p in flips:
        row = df[(df.event == ev) & (df.model == "E0")].iloc[0]
        o = pvec(row.Rj_orig)[pidx[p]]
        pm = pvec(row.Rj_placebo_median)[pidx[p]]
        per_draw_pass = [d[pidx[p]] for d in row.Rj_placebo_draws]
        flip_rows.append({"cell": f"{ev}-{p}", "E0_Rj_orig": o, "E0_Rj_placebo_median": pm,
                          "E0_placebo_pass_frac": round(float(np.mean(np.array(per_draw_pass) >= 0.5)), 2)})
    per_struct = {}
    for m in MODELS:
        sub = df[df.model == m]
        o = np.concatenate([pvec(x) for x in sub.Rj_orig])
        pm = np.concatenate([pvec(x) for x in sub.Rj_placebo_median])
        per_struct[m] = {"median_Rj_orig": round(float(np.median(o)), 3),
                         "median_Rj_placebo": round(float(np.median(pm)), 3),
                         "frac_up": round(float((pm > o).mean()), 2),
                         "frac_down": round(float((pm < o).mean()), 2)}
    changes_per_draw = []
    for k in range(N_DRAWS):
        nch = 0
        for _, row in df.iterrows():
            io = row.ident_orig
            ip = row.ident_placebo_per_draw[k]
            if list(io) != list(ip):
                nch += 1
        changes_per_draw.append(int(nch))
    summary = {
        "purpose": "B8: magnitude-matched placebo for the datum-offset correction arm - "
                   "offsets shuffled across stations within each event (marginal magnitude "
                   "distribution preserved exactly, station pairing broken); 10 draws, "
                   "seeds 20261202 + ev_idx*100 + k; inference-layer recomputation on the "
                   "archived final grids, zero new simulations; s2 re-anchored by the same "
                   "rule, phi and QC unchanged (isomorphic to p3_ra8_datum_arm.py)",
        "n_draws": N_DRAWS,
        "registered_flip_cells_under_placebo": flip_rows,
        "per_structure_Rj": per_struct,
        "grading_label_changes_orig_to_placebo_per_draw": changes_per_draw,
        "flip_cells_pass_frac_placebo": round(float(np.mean([r["E0_placebo_pass_frac"] for r in flip_rows])), 2),
    }
    json.dump(summary, open(os.path.join(G10, "datum_placebo_summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
