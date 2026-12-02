# -*- coding: utf-8 -*-
"""B7 (模拟评审 R1): 替代种子完整输出 —— 注册 twin 管线在注册种子集 {0..9} 之外
以替代种子 {10, 11} 重跑完整反演判级, 检验种子层可复现性。
- 零新 SWMM 运行: 复用注册真值运行 (output/p2/twin/runs/) 与注册锚点 W 底图
  (emu_err_map_val_v2.npy), 仅创新项注入种子变更 (A16 共享创新项 DGP);
- 管线/设计/冻结阈值与注册 twin 逐字同构 (p2a_twin_posterior.py), 仅
  SEEDS=[10,11] 与输出目录不同;
- 产出: output/p2/twin_altseed/{twin_altseed_results.csv, twin_altseed_raw.json,
  twin_altseed_summary.json}; 归档副本 → output/p2/gate10/。
"""
import os
import sys
import json
import numpy as np
import pandas as pd

sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2")
sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2/ems_archive")
import p2lib
from p2_emulator_gate import load_runs
from p2_posterior_matrixA import (recon_series, zoom_eval, posterior_diag, TAU_GRID,
                                  PRIOR_LO, PRIOR_HI)
from p2_likelihoods_v3 import DiagLikV3
from p2a_twin_posterior import innov_draw, TRUTHS, MISMATCH, TAU_B, load_truth

BASE = "E:/work/workBuddy/BlueHeartV2"
TWIN = os.path.join(BASE, "output", "p2", "twin")
OUT = os.path.join(BASE, "output", "p2", "twin_altseed")
G10 = os.path.join(BASE, "output", "p2", "gate10")
SEEDS = [10, 11]          # 注册种子集 {0..9} 之外的替代种子
ELL_GRID = [0.15, 0.25, 0.4, 0.6, 0.85]

os.makedirs(OUT, exist_ok=True)

X, Y, tidx, cols_nodes = load_runs()
n_runs, T, n_st = Y.shape
print(f"ensemble runs={n_runs}, T={T}, stations={n_st}", flush=True)
Xs = (X - X.min(0)) / (X.max(0) - X.min(0))
Ym, Ys = Y.mean(0), Y.std(0) + 1e-6
Z = ((Y - Ym[None]) / Ys[None]).reshape(n_runs, -1)
Zc = Z - Z.mean(0)
U, S, Vt = np.linalg.svd(Zc, full_matrices=False)
n_pc = int(np.searchsorted(np.cumsum(S ** 2 / (S ** 2).sum()), 0.999) + 1)
scores = Zc @ Vt[:n_pc].T
Zmean = Z.mean(0)
gps = []
for l in range(n_pc):
    y = scores[:, l]
    best, best_rmse = 0.4, np.inf
    for ell in ELL_GRID:
        from p2_emulator_gate import GP
        g = GP(Xs, y, ell=ell)
        Kinv_a = np.linalg.solve(g.L.T, np.linalg.solve(g.L, np.eye(len(y))))
        loo = y - g.alpha / np.diag(Kinv_a)
        rmse = float(np.sqrt(((loo - y) ** 2).mean()))
        if rmse < best_rmse:
            best, best_rmse = ell, rmse
    gps.append(GP(Xs, y, ell=best, sn2=best_rmse ** 2))
print(f"GP fitted ({n_pc} PCs)", flush=True)

O_real, M = p2lib.load_obs_matrix(tidx, cols_nodes)
M, qc_excl = p2lib.qc_stations(O_real, M, Y.mean(0).T)
N_eff = int(M.sum())
print(f"mask valid: {N_eff}; QC excluded: {qc_excl}", flush=True)
Ybase = Y.mean(0).T
sig_i = np.array([np.std((O_real[i] - Ybase[i])[M[i]]) if M[i].sum() > 30 else 0.05
                  for i in range(n_st)])
phi_list = []
for i in range(n_st):
    ok = M[i] & np.roll(M[i], 1)
    ok[0] = False
    if ok.sum() > 30:
        a = (O_real[i, 1:] - Ybase[i, 1:])[ok[1:]]
        b = (O_real[i, :-1] - Ybase[i, :-1])[ok[1:]]
        if a.std() > 1e-6:
            phi_list.append(float(np.clip(np.corrcoef(a, b)[0, 1], 0.0, 0.95)))
phi_gen = float(np.median(phi_list)) if phi_list else 0.5
print(f"sigma_i median={np.median(sig_i):.4f}; phi_gen={phi_gen:.2f}", flush=True)

W_MAP = np.load(os.path.join(TWIN, "emu_err_map_val_v2.npy"))
assert W_MAP.shape == (T, n_st)
lik = DiagLikV3(W_MAP, M, T, n_st, TAU_GRID)


def est_phi(O_synth):
    phis = []
    for i in range(n_st):
        ok = M[i] & np.roll(M[i], 1)
        ok[0] = False
        if ok.sum() > 30:
            a = (O_synth[i, 1:] - Ybase[i, 1:])[ok[1:]]
            b = (O_synth[i, :-1] - Ybase[i, :-1])[ok[1:]]
            phis.append(float(np.clip(np.corrcoef(a, b)[0, 1], 0.0, 0.95))
                        if a.std() > 1e-6 else 0.5)
        else:
            phis.append(0.5)
    return np.array(phis)


def wquant(ll, grid, d, qs):
    w = np.exp(ll - np.nanmax(ll))
    w = np.where(np.isfinite(w), w, 0.0)
    w /= w.sum()
    x = grid[:, d]
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    return [float(np.interp(q, cw, x[o])) for q in qs]


def invert(model, O_synth, phi_s):
    lik.set_phi(phi_s)

    def ev(grid):
        Yg = recon_series(grid, gps, Vt, Zmean, Ys, Ym, n_pc, T, n_st,
                          xlim=(X.min(0), X.max(0))).astype(np.float64)
        e = (O_synth.T[None] - Yg)
        e = np.where(M.T[None], e, 0.0)
        s2_hi = max((e[0] ** 2).sum() / N_eff, 1e-6)
        s2_grid = np.geomspace(s2_hi * 1e-4, s2_hi, 8)
        if model == "E0":
            return lik.e0_ll(e, s2_grid)
        if model == "E1":
            return lik.e1_ll(e, s2_grid)
        return lik.e2_ll(e, s2_grid)

    ll, grid, bnd, resolved = zoom_eval(ev)
    diag, _, _, support = posterior_diag(ll, grid)
    return {"R_j": [d["R_j"] for d in diag], "sd": [d["sd"] for d in diag],
            "mean": [d["mean"] for d in diag], "info": [d["info_nats"] for d in diag],
            "ci": [wquant(ll, grid, d, [0.025, 0.975]) for d in range(3)],
            "support": int(support), "resolved": bool(resolved)}


cases = []
for tid, th in TRUTHS.items():
    Yt = load_truth(tid, tidx, cols_nodes)
    for g in ("E0", "E1", "E2"):
        for seed in SEEDS:
            cases.append({"case": tid, "gen": g, "seed": seed, "truth": th, "Yt": Yt})
for mid in MISMATCH:
    Yt = load_truth(mid, tidx, cols_nodes)
    for seed in SEEDS:
        cases.append({"case": mid, "gen": "E2", "seed": seed,
                      "truth": TRUTHS[MISMATCH[mid]], "Yt": Yt, "mismatch": mid})
print(f"total cases: {len(cases)} (each inverted under E0/E1/E2)", flush=True)

run_ids = {r: i for i, r in enumerate(list(TRUTHS) + list(MISMATCH))}
rows, raw, obs_cache = [], {}, {}
for k, c in enumerate(cases):
    key = (c["case"], c["seed"])
    if key not in obs_cache:  # CRN: 每 (真值, 种子) 抽一次共享创新项
        rng = np.random.default_rng(run_ids[c["case"]] * 1000 + 700 + c["seed"])
        obs_cache[key] = innov_draw(c["Yt"], M, sig_i, phi_gen, rng)
    O_s = obs_cache[key][c["gen"]]
    phi_s = est_phi(O_s)
    raw.setdefault(c["case"], {}).setdefault(c["gen"], {}).setdefault(str(c["seed"]), {})
    for m in ("E0", "E1", "E2"):
        r = invert(m, O_s, phi_s)
        raw[c["case"]][c["gen"]][str(c["seed"])][m] = r
        cov = [float(r["ci"][d][0] <= c["truth"][d] <= r["ci"][d][1]) for d in range(3)]
        bias = [r["mean"][d] - c["truth"][d] for d in range(3)]
        ident = [bool(r["R_j"][d] >= 0.5 and r["info"][d] >= 0.1) for d in range(3)]
        rows.append({"case": c["case"], "gen": c["gen"], "invert": m, "seed": c["seed"],
                     "mismatch": c.get("mismatch", ""), "truth": c["truth"],
                     "cov": cov, "bias": [round(x, 5) for x in bias],
                     "R_j": [round(x, 3) for x in r["R_j"]],
                     "post_sd": [float(f"{x:.2e}") for x in r["sd"]],
                     "ident": ident, "support": r["support"], "resolved": r["resolved"]})
    if (k + 1) % 10 == 0:
        print(f"  {k+1}/{len(cases)} cases done", flush=True)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "twin_altseed_results.csv"), index=False)
json.dump(raw, open(os.path.join(OUT, "twin_altseed_raw.json"), "w"),
          indent=1, default=float)

# 汇总: 对角覆盖率 / 判级率 / 跨结构翻转 — 与注册 twin 同口径
diag_df = df[df["gen"] == df["invert"]]
cov_summary, ident_summary = {}, {}
for m in ("E0", "E1", "E2"):
    sub = diag_df[diag_df["invert"] == m]
    for d in range(3):
        cov_summary[f"{m}_n{d+1}"] = round(float(sub["cov"].apply(lambda x: x[d]).mean()), 4)
        ident_summary[f"{m}_n{d+1}"] = round(float(sub["ident"].apply(lambda x: x[d]).mean()), 4)
flip_cells = int(sum(sum(r) for r in df["flip"])) if "flip" in df else None
# 对照: 注册 twin 同种子集合的判级
import ast
reg = pd.read_csv(os.path.join(TWIN, "twin_results.csv"))
reg["ident"] = reg["ident"].apply(
    lambda s: ast.literal_eval(s) if isinstance(s, str) else s)
reg_diag = reg[(reg["gen"] == reg["invert"])]
reg_ident = {f"{m}_n{d+1}": round(float(
    reg_diag[reg_diag["invert"] == m]["ident"].apply(lambda x: x[d]).mean()), 4)
    for m in ("E0", "E1", "E2") for d in range(3)}

summary = {
    "purpose": "B7 (R1 reproducibility): full alternative-seed replication of the "
               "registered twin grading pipeline with innovation seeds {10, 11} "
               "(outside the registered set {0..9}); zero new SWMM runs",
    "seeds": SEEDS, "n_cases": len(cases), "n_inversions": 3 * len(cases),
    "injection": {"sigma_i_median": float(np.median(sig_i)), "phi_gen": phi_gen,
                  "tau_b": TAU_B},
    "coverage_diag_altseed": cov_summary,
    "ident_rate_diag_altseed": ident_summary,
    "ident_rate_diag_registered_seeds0_9": reg_ident,
    "max_abs_ident_rate_diff": max(abs(ident_summary[k] - reg_ident[k]) for k in ident_summary),
    "note": "Pipeline/design/frozen A25 thresholds identical to the registered twin "
            "(p2a_twin_posterior.py); only the innovation-draw seeds differ. RNG streams: "
            "default_rng(case_id*1000 + 700 + seed) — disjoint from the registered "
            "case_id*100 + seed streams.",
}
json.dump(summary, open(os.path.join(OUT, "twin_altseed_summary.json"), "w"), indent=1)
# 归档副本
import shutil
for f in ("twin_altseed_results.csv", "twin_altseed_summary.json"):
    shutil.copy(os.path.join(OUT, f), os.path.join(G10, f))
print(json.dumps(summary, indent=1))
