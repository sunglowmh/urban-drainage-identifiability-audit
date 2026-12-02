# -*- coding: utf-8 -*-
"""B1 (模拟评审 R1-MAJOR1): profile quasi-posterior 的 MCMC 交叉验证
目的: 网格化 profile quasi-posterior (§3.1) 是否被 MCMC 独立复现 —— 检验自适应
      网格收缩是否扭曲后验位置/宽度 (多峰/边界堆积风险)。
案例 (3 个, 覆盖三类后验形态):
  ev01/E1  边界堆积 (E1 n2 后验均值贴上界 0.0217, 翻转单元 ev01-n1)
  ev05/E0  低覆盖事件 (17/30 站, 翻转单元 ev05-n2)
  ev08/E2  高信息跨结构一致事件 (E2-n1 为 twin MARGINAL 格)
目标密度: 与注册网格完全同构 — exp(profile loglik) 于先验盒 [0.009,0.022]^3,
  s2 (E2 另有 tau) 在 8 点几何网格上 profile; s2 网格锚 = zoom_eval 最终层
  e[0] 残差尺度 (与注册网格一致, MCMC 全程固定, 见 SI)。
采样器: DEMC/DREAM 族 (ter Braak & Vrugt 2008): 多链差分进化 proposal,
  批量评估 (每代全部链一次 recon_series + 一次似然), 燃烧期 gamma 自适应。
产出: output/p2/mcmc_check/mcmc_check_<ev>_<m>.json + 汇总
      (工作区) + gate10/mcmc_check_summary.json (归档副本)。
零新 SWMM 运行: 全部复用 runs_xev 已归档 LHS 与 wmap_evXX_v2.npy。
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2")
sys.path.insert(0, "E:/work/workBuddy/BlueHeartV2/ems_archive")
import p2lib
from p2b_realdata_v3 import fit_gp, phi_from_residuals
from p2_posterior_matrixA import (recon_series, zoom_eval, posterior_diag,
                                  TAU_GRID, PRIOR_LO, PRIOR_HI)
from p2_likelihoods_v3 import DiagLikV3

BASE = "E:/work/workBuddy/BlueHeartV2"
P2 = os.path.join(BASE, "output", "p2")
G10 = os.path.join(P2, "gate10")
OUTDIR = os.path.join(P2, "mcmc_check")

CASES = [("ev01", "E1"), ("ev05", "E0"), ("ev08", "E2")]
VAR_PRIOR = (PRIOR_HI - PRIOR_LO) ** 2 / 12.0
# 采样器配置 (预声明)
N_CH, N_GEN, BURN, THIN = 10, 20000, 6000, 5
GAMMA_HI_P, SEED_BASE = 0.7, 20261201
# 一致性判据 (预声明): |Δmean| <= max(3×MCMC均值MCSE, 0.5%先验宽)
#                      且 |ΔR_j| <= 0.05 且 CI 端点差 <= 1% 先验宽
TOL_MEAN_ABS = 0.005 * (PRIOR_HI - PRIOR_LO)
TOL_RJ = 0.05
TOL_CI = 0.01 * (PRIOR_HI - PRIOR_LO)

JOBS = [j for j in json.load(open(os.path.join(P2, "jobs_xev.json")))]


def load_event_env(eid):
    """载入事件 GP / W / 观测 QC / phi — 与 xev v2 注册管线同构"""
    jobs = [j for j in JOBS if j["event_id"] == eid and "run_" in os.path.basename(j["run_dir"])]
    assert len(jobs) == 90, f"{eid}: expect 90 lhs runs, got {len(jobs)}"
    X = np.array([j["rough"] for j in jobs])
    s0 = pd.read_csv(jobs[0]["run_dir"] + "/series.csv", index_col=0, parse_dates=True)
    s0.index = pd.to_datetime(s0.index, utc=True)
    tidx = s0.index
    sel30 = pd.read_csv(os.path.join(p2lib.P1, "pilot_30_stations.csv"))
    cols_nodes = sel30["node_id"].unique().tolist()
    Y = np.stack([
        pd.read_csv(j["run_dir"] + "/series.csv", index_col=0, parse_dates=True)
        .assign(index=lambda d: pd.to_datetime(d.index, utc=True))
        .reindex(columns=cols_nodes).reindex(index=tidx).to_numpy(dtype=np.float64)
        for j in jobs], 0)
    assert not np.isnan(Y).any(), f"{eid}: ensemble alignment failure"
    T, n_st = Y.shape[1], Y.shape[2]
    gps, Vt, Ym, Ys, n_pc, Zmean = fit_gp(X, Y)
    xlim = (X.min(0), X.max(0))
    W = np.load(os.path.join(P2, "xev", f"wmap_{eid}_v2.npy"))
    assert W.shape == (T, n_st)
    O, M = p2lib.load_obs_matrix(tidx, cols_nodes)
    M, qc_excl = p2lib.qc_stations(O, M, Y.mean(0).T)
    Ybase = Y.mean(0).T
    phi = phi_from_residuals(O, M, Ybase)
    return dict(eid=eid, X=X, T=T, n_st=n_st, gps=gps, Vt=Vt, Ym=Ym, Ys=Ys,
                n_pc=n_pc, Zmean=Zmean, xlim=xlim, W=W, O=O, M=M, phi=phi,
                Ybase=Ybase, qc_excl=qc_excl)


def make_logpost(env, model):
    """先建注册网格 (zoom_eval, 与 invert_real 同构并复现校验), 再由最终层
    s2 锚构造固定 s2 网格的 logpost(θ) — MCMC 目标密度与网格目标一致"""
    O, M, W, phi = env["O"], env["M"], env["W"], env["phi"]
    T, n_st = env["T"], env["n_st"]
    N_eff = int(M.sum())
    lik = DiagLikV3(W, M, T, n_st, TAU_GRID)
    lik.set_phi(phi)
    state = {}

    def core_ll(grid, s2_grid):
        Yg = recon_series(np.asarray(grid, dtype=float), env["gps"], env["Vt"],
                          env["Zmean"], env["Ys"], env["Ym"], env["n_pc"], T, n_st,
                          xlim=env["xlim"]).astype(np.float64)
        e = (O.T[None] - Yg)
        e = np.where(M.T[None], e, 0.0)
        if model == "E0":
            return lik.e0_ll(e, s2_grid)
        if model == "E1":
            return lik.e1_ll(e, s2_grid)
        return lik.e2_ll(e, s2_grid)

    def ev(grid):
        e0row = None
        Yg = recon_series(np.asarray(grid, dtype=float), env["gps"], env["Vt"],
                          env["Zmean"], env["Ys"], env["Ym"], env["n_pc"], T, n_st,
                          xlim=env["xlim"]).astype(np.float64)
        e = (O.T[None] - Yg)
        e = np.where(M.T[None], e, 0.0)
        s2_hi = max((e[0] ** 2).sum() / N_eff, 1e-6)
        sg = np.geomspace(s2_hi * 1e-4, s2_hi, 8)
        state["s2_grid"] = sg
        return core_ll(grid, sg)

    ll, grid, bnd, resolved = zoom_eval(ev)
    diag, w, eff, support = posterior_diag(ll, grid)
    final_s2 = state["s2_grid"]

    def wquant(d, qs):
        ww = np.exp(ll - np.nanmax(ll))
        ww = np.where(np.isfinite(ww), ww, 0.0)
        ww /= ww.sum()
        x = grid[:, d]
        o = np.argsort(x)
        cw = np.cumsum(ww[o])
        return [float(np.interp(q, cw, x[o])) for q in qs]

    grid_res = {
        "R_j": [float(d["R_j"]) for d in diag],
        "mean": [float(d["mean"]) for d in diag],
        "sd": [float(d["sd"]) for d in diag],
        "info": [float(d["info_nats"]) for d in diag],
        "ci": [wquant(d, [0.025, 0.975]) for d in range(3)],
        "support": int(support), "resolved": bool(resolved),
        "s2_grid_anchor": [float(x) for x in final_s2],
    }

    def logpost(theta):
        theta = np.atleast_2d(np.asarray(theta, dtype=float))
        out = np.full(len(theta), -np.inf)
        inb = np.all((theta >= PRIOR_LO) & (theta <= PRIOR_HI), axis=1)
        if inb.any():
            out[inb] = core_ll(theta[inb], final_s2)
        return out

    return grid_res, logpost, (ll, grid, bnd, resolved)


def split_rhat(chains):
    """chains: (n_ch, n_draw) 单参数; split-R-hat"""
    n_ch, n = chains.shape
    half = n // 2
    segs = np.concatenate([chains[:, :half], chains[:, half:2 * half]], axis=0)
    m = segs.mean(1)
    W = segs.var(1, ddof=1).mean()
    B = half * m.var(ddof=1)
    var_hat = (half - 1) / half * W + B / half
    return float(np.sqrt(var_hat / W)) if W > 0 else 1.0


def ess(chains):
    """逐链自相关初盘估计 (Geyer 初始单调序列) 后求和"""
    total = 0.0
    for c in chains:
        n = len(c)
        x = c - c.mean()
        acf = np.correlate(x, x, mode="full")[n - 1:] / (np.arange(n, 0, -1) * x.var() + 1e-300)
        s = 1.0
        t = 1
        while t + 1 < n:
            pair = acf[t] + acf[t + 1]
            if pair < 0:
                break
            s += 2 * pair
            t += 2
        total += max(n / s, 1.0)
    return float(total)


def dream(logpost, seed):
    rng = np.random.default_rng(seed)
    X = rng.uniform(PRIOR_LO, PRIOR_HI, size=(N_CH, 3))
    lp = logpost(X)
    assert np.all(np.isfinite(lp)), "initial chain points must be in-support"
    keep = []
    gscale = np.ones(N_CH)
    n_acc = np.zeros(N_CH)
    for g in range(N_GEN):
        prop = np.empty_like(X)
        for i in range(N_CH):
            others = rng.choice([j for j in range(N_CH) if j != i], 2, replace=False)
            u = rng.random()
            gamma = (rng.uniform(0.5, 1.0) if u < GAMMA_HI_P else rng.uniform(0.1, 0.5))
            gamma *= gscale[i]
            prop[i] = X[i] + gamma * (X[others[0]] - X[others[1]]) \
                + rng.normal(0, 1e-9, 3)
        lp_prop = logpost(prop)
        loga = np.where(np.isfinite(lp_prop), lp_prop - lp, -np.inf)
        acc = np.log(rng.random(N_CH)) < loga
        X[acc] = prop[acc]
        lp[acc] = lp_prop[acc]
        n_acc += acc
        if g < BURN:  # 燃烧期 gamma 自适应 (Robbins-Monro, 截断 [0.5, 2])
            gscale = np.clip(gscale * np.exp((acc.astype(float) - 0.25) * 0.05), 0.5, 2.0)
        elif (g - BURN) % THIN == 0:
            keep.append(X.copy())
        if (g + 1) % 4000 == 0:
            print(f"    gen {g+1}/{N_GEN} acc={n_acc.mean()/ (g+1):.3f}", flush=True)
    draws = np.stack(keep)  # (n_keep, n_ch, 3)
    return draws, n_acc / N_GEN


def run_case(arg):
    eid, model, ci = arg
    t0 = time.time()
    print(f"[{eid}/{model}] loading environment...", flush=True)
    env = load_event_env(eid)
    grid_res, logpost, _ = make_logpost(env, model)
    # 复现校验: 网格重算 vs xev_raw_v2 登记
    reg = json.load(open(os.path.join(P2, "xev", "xev_raw_v2.json")))[eid]
    dR = [abs(grid_res["R_j"][d] - reg["R"][model][d]) for d in range(3)]
    dM = [abs(grid_res["mean"][d] - reg["post_mean"][model][d]) for d in range(3)]
    print(f"[{eid}/{model}] grid reproduction: max|dR_j|={max(dR):.4f}, "
          f"max|dmean|={max(dM):.2e}", flush=True)
    print(f"[{eid}/{model}] DREAM n_ch={N_CH} n_gen={N_GEN} burn={BURN}", flush=True)
    draws, acc_rate = dream(logpost, SEED_BASE + ci)
    res = {"event": eid, "model": model,
           "sampler": "DEMC/DREAM-family, 10 chains, DE proposal, "
                      "batched evaluation, gamma adaptation in burn-in",
           "n_chains": N_CH, "n_gen": N_GEN, "burn_in": BURN, "thin": THIN,
           "n_samples_kept": int(draws.shape[0] * N_CH),
           "acceptance_rate": [float(x) for x in acc_rate],
           "runtime_s": round(time.time() - t0, 1),
           "grid_recheck": {"max_abs_dRj_vs_registered": max(dR),
                            "max_abs_dmean_vs_registered": max(dM)},
           "grid": grid_res, "registered": {"R_j": reg["R"][model],
                                            "mean": reg["post_mean"][model],
                                            "sd": reg["post_sd"][model]}}
    per_param = []
    for d in range(3):
        smp = draws[:, :, d]
        mcmc_mean = float(smp.mean())
        mcmc_var = float(smp.var(ddof=1))
        mcse = float(smp.std(ddof=1) / np.sqrt(ess(smp)))
        q = np.percentile(smp, [2.5, 97.5])
        rh = split_rhat(smp)
        e = ess(smp)
        row = {
            "param": f"n{d+1}",
            "mcmc_mean": mcmc_mean, "mcmc_sd": float(np.sqrt(mcmc_var)),
            "mcmc_R_j": 1.0 - mcmc_var / VAR_PRIOR,
            "mcmc_ci": [float(q[0]), float(q[1])],
            "grid_mean": grid_res["mean"][d], "grid_sd": grid_res["sd"][d],
            "grid_R_j": grid_res["R_j"][d], "grid_ci": grid_res["ci"][d],
            "d_mean": mcmc_mean - grid_res["mean"][d],
            "d_mean_over_grid_sd": (mcmc_mean - grid_res["mean"][d]) / max(grid_res["sd"][d], 1e-12),
            "d_R_j": (1.0 - mcmc_var / VAR_PRIOR) - grid_res["R_j"][d],
            "d_ci_low": float(q[0]) - grid_res["ci"][d][0],
            "d_ci_high": float(q[1]) - grid_res["ci"][d][1],
            "mcse_mean": mcse, "split_rhat": rh, "ess": e,
        }
        row["agree"] = bool(
            abs(row["d_mean"]) <= max(3 * mcse, TOL_MEAN_ABS)
            and abs(row["d_R_j"]) <= TOL_RJ
            and abs(row["d_ci_low"]) <= TOL_CI and abs(row["d_ci_high"]) <= TOL_CI)
        per_param.append(row)
        print(f"[{eid}/{model}] n{d+1}: dR_j={row['d_R_j']:+.4f} "
              f"dmean={row['d_mean_over_grid_sd']:+.2f}sd rhat={rh:.3f} "
              f"ess={e:.0f} agree={row['agree']}", flush=True)
    res["per_param"] = per_param
    res["all_agree"] = all(r["agree"] for r in per_param)
    os.makedirs(OUTDIR, exist_ok=True)
    fp = os.path.join(OUTDIR, f"mcmc_check_{eid}_{model}.json")
    json.dump(res, open(fp, "w"), indent=1, default=float)
    # 链样本落盘 (供复核)
    np.save(os.path.join(OUTDIR, f"mcmc_check_{eid}_{model}_draws.npy"),
            draws.astype(np.float32))
    print(f"[{eid}/{model}] done in {res['runtime_s']}s -> {fp}", flush=True)
    return res


if __name__ == "__main__":
    os.makedirs(OUTDIR, exist_ok=True)
    with ProcessPoolExecutor(max_workers=3) as ex:
        results = list(ex.map(run_case, [(e, m, i) for i, (e, m) in enumerate(CASES)]))
    summary = {
        "purpose": "B1 (R1-MAJOR1): MCMC cross-validation of the profile "
                   "quasi-posterior on three representative cases",
        "sampler_config": {"family": "DEMC/DREAM-family (ter Braak & Vrugt 2008 style "
                                     "differential-evolution Metropolis, 10 chains, "
                                     "batched likelihood evaluation)",
                           "n_chains": N_CH, "n_generations": N_GEN,
                           "burn_in": BURN, "thin": THIN,
                           "target": "exp(profile loglik) on the registered prior box; "
                                     "s2 (and tau for E2) profiled on the registered grids "
                                     "with the final-refinement-level anchor held fixed"},
        "agreement_rule": {"mean": "|dmean| <= max(3 x MCSE, 0.5% prior width)",
                           "R_j": "|dR_j| <= 0.05",
                           "CI_bounds": "|d bound| <= 1% prior width"},
        "cases": [{"event": r["event"], "model": r["model"],
                   "all_agree": r["all_agree"],
                   "per_param": [{"param": p["param"],
                                  "d_R_j": round(p["d_R_j"], 4),
                                  "d_mean_sd_units": round(p["d_mean_over_grid_sd"], 3),
                                  "d_ci_low_pw_pct": round(100 * p["d_ci_low"] / 0.013, 2),
                                  "d_ci_high_pw_pct": round(100 * p["d_ci_high"] / 0.013, 2),
                                  "split_rhat": round(p["split_rhat"], 4),
                                  "ess": int(p["ess"])}
                                 for p in r["per_param"]],
                   "runtime_s": r["runtime_s"]}
                  for r in results],
    }
    fp = os.path.join(OUTDIR, "mcmc_check_summary.json")
    json.dump(summary, open(fp, "w"), indent=1, default=float)
    print(json.dumps(summary, indent=1, default=float))
