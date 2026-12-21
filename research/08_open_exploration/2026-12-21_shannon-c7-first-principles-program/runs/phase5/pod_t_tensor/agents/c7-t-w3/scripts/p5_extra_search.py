#!/usr/bin/env python3
"""Phase-5 w3 extra rank search on remaining certificate-less candidates
(P3rec9; E77_0,6,7,10,11,13,16,24,28; F567 O34). Any rank64 -> Krawczyk64."""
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
NAMES = [
 'P3rec9_rank(7, 6, 7)',
 'E77_0_rank(7, 7, 6)_sz34','E77_6_rank(7, 7, 5)_sz34','E77_7_rank(7, 7, 6)_sz33',
 'E77_10_rank(7, 7, 6)_sz34','E77_11_rank(7, 7, 6)_sz34','E77_13_rank(7, 7, 5)_sz34',
 'E77_16_rank(7, 7, 5)_sz34','E77_24_rank(7, 7, 6)_sz34','E77_28_rank(7, 7, 5)_sz34',
 'O34_allones_567']
out = {"meta": {"agent": "c7-t-w3", "phase": 5, "note": "extra seed batch on remaining certificate-less set; rank diagnostic from float SVD; any rank64 certified by generic Krawczyk64 (outward-rounded binary64, exact-rational audit pending)."},
       "search": {}, "krawczyk64_new": {}}
t0 = time.time()
for nm in NAMES:
    T = kg.get_T_by_name(nm); Tn = np.asarray(L.T_to_numpy(T))
    best = {"max_rank": 0, "best_res": 1e9, "x": None}; t = time.time()
    for sd in [101,103,107,109,113,127,131,137,139,149]:
        rn, x = L.find_D4_numeric(T, restarts=2, seed=sd, max_nfev=120)
        if x is None: continue
        J = L.jacobian_d4(x, Tn); sv = np.linalg.svd(J, compute_uv=False); rk = int((sv > 1e-7).sum())
        if rk > best["max_rank"] or (rk == best["max_rank"] and rn < best["best_res"]):
            best = {"max_rank": rk, "best_res": rn, "x": x, "seed": sd}
        if rk == 64 and rn < 1e-11: break
    rec = {"max_rank": best["max_rank"], "best_residual": best["best_res"], "best_seed": best.get("seed"), "seconds": round(time.time()-t, 1)}
    out["search"][nm] = rec
    print(nm, rec, flush=True)
    if best["max_rank"] == 64 and best["x"] is not None:
        try:
            cert = kg.certify(nm, xstar=best["x"])
            out["krawczyk64_new"][nm] = cert
            print("  KRAWCZYK64", nm, cert.get("status"), cert.get("min_margin"), flush=True)
        except Exception as e:
            out["krawczyk64_new"][nm] = {"error": str(e)}
    with open(OUT / "p5_extra_search.json", "w") as f: json.dump(out, f, indent=1)
out["elapsed_s"] = round(time.time()-t0, 1)
with open(OUT / "p5_extra_search.json", "w") as f: json.dump(out, f, indent=1)
print("WROTE p5_extra_search.json elapsed", out["elapsed_s"])
