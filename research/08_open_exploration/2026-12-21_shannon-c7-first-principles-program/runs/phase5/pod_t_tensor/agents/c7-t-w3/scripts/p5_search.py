#!/usr/bin/env python3
"""Phase-5 w3: expanded full-rank-64 search on remaining hard candidates +
coordblock_p3_23_ones, with Krawczyk64 certification for any rank64 point.
Also nullspace-perturbation attempts for near-rank candidates and F567 O34."""
import sys, os, json, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathlib import Path
import numpy as np
import w3p5_lib as L
import importlib.util
spec = importlib.util.spec_from_file_location('kg', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'p4_krawczyk_general.py'))
kg = importlib.util.module_from_spec(spec); spec.loader.exec_module(kg)

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"

CAND_NAMES = [
 'O34_allones_567',
 'P3rec6_rank(7, 6, 7)','P3rec8_rank(7, 6, 7)','P3rec9_rank(7, 6, 7)','P3rec10_rank(7, 6, 7)',
 'P3rec11_rank(7, 6, 7)','P3rec13_rank(7, 6, 7)','P3rec15_rank(7, 6, 7)',
 'E77_0_rank(7, 7, 6)_sz34','E77_2_rank(7, 7, 7)_sz31','E77_6_rank(7, 7, 5)_sz34',
 'E77_7_rank(7, 7, 6)_sz33','E77_10_rank(7, 7, 6)_sz34','E77_11_rank(7, 7, 6)_sz34',
 'E77_13_rank(7, 7, 5)_sz34','E77_16_rank(7, 7, 5)_sz34','E77_17_rank(7, 7, 7)_sz32',
 'E77_24_rank(7, 7, 6)_sz34','E77_28_rank(7, 7, 5)_sz34',
 'coordblock_p3_23_ones',
]

def screen_basic(T):
    ranks = L.flattening_ranks(T)
    return ranks

out = {"meta": {"agent":"c7-t-w3","phase":5,
                "note":"Expanded rank search; ranks are float SVD of maps-only 64x84 Jacobian at numeric D4 solutions (diagnostic). Krawczyk64 records include xstar 84 floats and are outward-rounded IEEE binary64 interval checks; exact-rational independent audits pending unless noted."},
       "screen": {}, "rank_search": {}, "krawczyk64_new": {}, "perturbation": {}}
t0 = time.time()
for nm in CAND_NAMES:
    T = kg.get_T_by_name(nm)
    Tn = np.asarray(L.T_to_numpy(T))
    ranks = screen_basic(T)
    rec = {"ranks_Q": ranks,
           "support_size": sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0)}
    # coordinate check deferred (coordblock intentionally none; known from phase4)
    best = {"max_rank": 0, "best_res": 1e9, "x": None}
    t = time.time()
    seeds = [3, 11, 23, 37, 41, 53, 67, 79]
    for sd in seeds:
        rn, x = L.find_D4_numeric(T, restarts=2, seed=sd, max_nfev=120)
        if x is None: continue
        J = L.jacobian_d4(x, Tn); sv = np.linalg.svd(J, compute_uv=False); rk = int((sv > 1e-7).sum())
        if rk > best["max_rank"] or (rk == best["max_rank"] and rn < best["best_res"]):
            best = {"max_rank": rk, "best_res": rn, "x": x, "seed": sd}
        if rk == 64 and rn < 1e-11: break
    rec.update({"max_rank": best["max_rank"], "best_residual": best["best_res"],
                "best_seed": best.get("seed"), "seconds": round(time.time()-t, 2)})
    out["screen"][nm] = rec
    print(nm, "ranks", ranks, "max_rank", best["max_rank"], "res", best["best_res"], flush=True)
    if best["max_rank"] == 64 and best["x"] is not None:
        try:
            cert = kg.certify(nm, xstar=best["x"])
            out["krawczyk64_new"][nm] = cert
            print("  KRAWCZYK64", nm, cert.get("status"), "margin", cert.get("min_margin"), flush=True)
        except Exception as e:
            out["krawczyk64_new"][nm] = {"error": str(e)}
    with open(OUT / "p5_search.json", "w") as f: json.dump(out, f, indent=1)

# Perturbation/multi-start intensification for candidates with max rank >= 59 and F567
near = [nm for nm, rec in out["screen"].items() if rec["max_rank"] >= 59] + ['O34_allones_567']
near = sorted(set(near))
from scipy.optimize import least_squares
rng = np.random.default_rng(20261221)
for nm in near:
    T = kg.get_T_by_name(nm); Tn = np.asarray(L.T_to_numpy(T))
    rn, x = L.find_D4_numeric(T, restarts=4, seed=301, max_nfev=200)
    if x is None: continue
    J = L.jacobian_d4(x, Tn); U, s, Vt = np.linalg.svd(J, full_matrices=True)
    rk0 = int((s > 1e-7).sum())
    null = Vt[rk0:, :]
    best = {"max_rank": rk0, "best_res": rn, "trials": 0}
    t = time.time()
    for trial in range(20):
        if null.shape[0] == 0:
            # no nullspace: perturb random directions
            v = rng.normal(size=84); v = v / np.linalg.norm(v)
        else:
            # random combination of nullspace directions
            v = null.T @ rng.normal(size=null.shape[0]); v = v / np.linalg.norm(v)
        eps = rng.choice([1e-2, 3e-2, 1e-1, 3e-1, 1.0])
        xp = x + eps * v
        try:
            res = least_squares(lambda z: L.residual_vec(z, Tn), xp, jac=lambda z: L.jacobian_d4(z, Tn),
                                method='trf', max_nfev=120, ftol=1e-15, xtol=1e-15, gtol=1e-15)
            xr = res.x; rr = float(np.linalg.norm(res.fun) / 4.0)
            Jr = L.jacobian_d4(xr, Tn); svr = np.linalg.svd(Jr, compute_uv=False); rk = int((svr > 1e-7).sum())
            if rk > best["max_rank"] or (rk == best["max_rank"] and rr < best["best_res"]):
                best = {"max_rank": rk, "best_res": rr, "trials": trial + 1, "eps": float(eps), "x": xr}
            if rk == 64 and rr < 1e-11:
                # attempt Krawczyk on this xstar
                try:
                    cert = kg.certify(nm, xstar=xr)
                    out["krawczyk64_new"][nm] = cert
                    print("  PERTURB KRAWCZYK64", nm, cert.get("status"), flush=True)
                except Exception as e:
                    out["krawczyk64_new"][nm] = {"error": str(e)}
                break
        except Exception:
            pass
    # do not persist x arrays for non-pass except small
    summary = {k: v for k, v in best.items() if k != "x"}
    summary["seconds"] = round(time.time() - t, 2)
    out["perturbation"][nm] = summary
    print("PERT", nm, summary, flush=True)
    with open(OUT / "p5_search.json", "w") as f: json.dump(out, f, indent=1)

out["elapsed_s"] = round(time.time() - t0, 2)
with open(OUT / "p5_search.json", "w") as f: json.dump(out, f, indent=1)
print("WROTE p5_search.json elapsed", out["elapsed_s"])
