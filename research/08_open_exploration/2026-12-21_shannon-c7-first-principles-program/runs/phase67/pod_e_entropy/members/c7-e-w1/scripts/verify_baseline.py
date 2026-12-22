#!/usr/bin/env python3
"""Phase 67 w1: verify n15 rank-5 record baseline exactly, benchmark evaluator."""
import sys, os, json, time
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n15eval as E

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

K15 = [
 [1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]

def main():
    t0 = time.time()
    key = E.rref_key(K15, 15, 5)
    assert key == tuple(tuple(r) for r in K15), "rows not RREF"
    rank = E.rank_mod7(K15)
    bad = E.bad_count(K15)
    ev = E.Evaluator()
    r = ev.eval_key(key, want_levels=True)
    out = {"phase": 67, "worker": "c7-pod-e/p67-w1", "K15": K15,
           "rank": rank, "bad": int(bad), "nonzero_total": 16806,
           "D_size": r["D_size"], "Z": r["Z"], "Ea": r["Ea"], "target": r["target"],
           "C_full": r["C_full"],
           "R_phi": r["R_phi"], "R2": r["R2"], "R_J": r["R_J"],
           "R_full": r["R_full"], "HminusL": r["HminusL"],
           "levels": {k: r[k] for k in ("EC","EL","EP","EH","nodes")}}
    # timing benchmark: full eval (MITM + stats) vs stats-only with cached D
    N = 40
    ts = time.time()
    for _ in range(N):
        ev.eval_key(key)
    out["ms_full_eval"] = (time.time() - ts) / N * 1000
    D, wt, w = ev.D_of(key)
    ts = time.time()
    for _ in range(N):
        E.stats_from_D(D, wt, 15, weights=w)
    out["ms_stats_only"] = (time.time() - ts) / N * 1000
    ts = time.time()
    for _ in range(N):
        E.build_D_fast(np.asarray(key), 15, (7,8), return_weights=True)
    out["ms_build_D_only"] = (time.time() - ts) / N * 1000
    ts = time.time()
    for _ in range(N):
        E.bad_count(K15)
    out["ms_bad_count"] = (time.time() - ts) / N * 1000
    out["brief_match"] = {
        "rank": rank == 5, "bad": int(bad) == 0, "D": r["D_size"] == 539,
        "R_phi": abs(r["R_phi"] - 0.7019461729036891) < 1e-12,
        "R2": abs(r["R2"] - 0.429171462758733) < 1e-12,
        "R_J": abs(r["R_J"] - 0.31821269425234) < 1e-12,
        "R_full": abs(r["R_full"] - (-0.18767988723644)) < 1e-12,
        "HminusL": abs(r["HminusL"] - 1.47017317685226) < 1e-12,
        "Ea": abs(r["Ea"] - 5.026707944855289) < 1e-12,
        "target": abs(r["target"] - 2.960040338810423) < 1e-12,
    }
    out["all_baseline_checks_ok"] = all(out["brief_match"].values())
    out["wall_s"] = time.time() - t0
    (OUT / "verify_baseline.json").write_text(json.dumps(out, indent=1))
    print({k: out[k] for k in ("rank","bad","D_size","R_phi","R2","R_J","R_full","HminusL","Ea","target")})
    print("ms full/stats/buildD/bad", out["ms_full_eval"], out["ms_stats_only"], out["ms_build_D_only"], out["ms_bad_count"])
    print("checks", out["brief_match"], out["all_baseline_checks_ok"])

if __name__ == "__main__":
    main()
