#!/usr/bin/env python3
"""Broader full-rank (64) search over all remaining numeric-only candidates and
perturbation exploration for F567 O34. If a rank-64 numeric D4 solution is found,
attempt generic Krawczyk64 certificate and persist xstar."""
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
scr = json.loads((OUT / "p4_screen_all.json").read_text())["candidates"]
done = {"E77_9_rank(7, 7, 7)_sz33", "E77_20_rank(7, 7, 6)_sz34"}
names = [n for n, v in scr.items() if not v["exact_Q_ge_4"] and n not in done]
out = {"meta": {"agent": "c7-t-w3", "phase": 4,
                "note": "Broader multi-seed rank search; rank computed by float SVD of maps-only Jacobian at numeric D4 solutions (diagnostic; residual ~1e-16). Any rank64 triggers generic Krawczyk64 certificate."},
       "rank_search": {}, "krawczyk64_new": {}, "f567_perturbation": {}}
t0 = time.time()
for nm in names:
    T = kg.get_T_by_name(nm); Tn = np.asarray(L.T_to_numpy(T))
    best = {"max_rank": 0, "best_res": 1e9, "x": None}
    t = time.time()
    for sd in [1, 7, 13, 19, 29]:
        rn, x = L.find_D4_numeric(T, restarts=2, seed=sd, max_nfev=100)
        if x is None: continue
        J = L.jacobian_d4(x, Tn); sv = np.linalg.svd(J, compute_uv=False); rk = int((sv > 1e-7).sum())
        if rk > best["max_rank"] or (rk == best["max_rank"] and rn < best["best_res"]):
            best = {"max_rank": rk, "best_res": rn, "x": x}
        if rk == 64 and rn < 1e-11: break
    rec = {"max_rank": best["max_rank"], "best_residual": best["best_res"], "seconds": round(time.time()-t, 1)}
    out["rank_search"][nm] = rec
    print(nm, rec, flush=True)
    if best["max_rank"] == 64 and best["x"] is not None:
        try:
            cert = kg.certify(nm, xstar=best["x"])
            out["krawczyk64_new"][nm] = cert
            print("  KRAWCZYK", nm, cert.get("status"), cert.get("min_margin"), flush=True)
        except Exception as e:
            out["krawczyk64_new"][nm] = {"error": str(e)}
    with open(OUT / "p4_rank_search_all.json", "w") as f: json.dump(out, f, indent=1)

# F567 perturbation exploration: take best numeric solution and perturb along nullspace
nm = "O34_allones_567"
T = kg.get_T_by_name(nm); Tn = np.asarray(L.T_to_numpy(T))
rn, x = L.find_D4_numeric(T, restarts=6, seed=101, max_nfev=250)
J = L.jacobian_d4(x, Tn); U, s, Vt = np.linalg.svd(J, full_matrices=True)
null = Vt[58:, :]  # 84-58=26 dimensional approximate nullspace directions
rng = np.random.default_rng(7)
best = {"max_rank": int((s > 1e-7).sum()), "best_res": rn}
t = time.time()
from scipy.optimize import least_squares
for trial in range(24):
    v = null[rng.integers(0, null.shape[0])]
    eps = rng.choice([1e-2, 3e-2, 1e-1, 3e-1])
    xp = x + eps * v
    # refine with least_squares from perturbed point
    try:
        res = least_squares(lambda z: L.residual_vec(z, Tn), xp, jac=lambda z: L.jacobian_d4(z, Tn),
                            method='trf', max_nfev=120, ftol=1e-15, xtol=1e-15, gtol=1e-15)
        xr = res.x; rr = float(np.linalg.norm(res.fun) / 4.0)
        Jr = L.jacobian_d4(xr, Tn); svr = np.linalg.svd(Jr, compute_uv=False); rk = int((svr > 1e-7).sum())
        if rk > best["max_rank"] or (rk == best["max_rank"] and rr < best["best_res"]):
            best = {"max_rank": rk, "best_res": rr, "trial": trial, "eps": float(eps)}
        if rk == 64 and rr < 1e-11:
            print("F567 found rank64 at trial", trial, flush=True)
            break
    except Exception:
        pass
out["f567_perturbation"] = {"summary": best, "seconds": round(time.time()-t, 1)}
print("F567 perturbation summary", out["f567_perturbation"], flush=True)
out["elapsed_s"] = round(time.time()-t0, 1)
with open(OUT / "p4_rank_search_all.json", "w") as f: json.dump(out, f, indent=1)
print("WROTE p4_rank_search_all.json elapsed", out["elapsed_s"])
