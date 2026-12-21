#!/usr/bin/env python3
"""Light Round-2 search for a strip-local counterexample in the corrected
tracial formulation: rank-1 C7-cyclic cross-orthogonal line families, then
exact per-message SDP f_i = max {sum_b Tr X_i^b : X_i^b supported on line,
sum_b X_i^b <= I_d}; for rank-1 supports the optimum total is sum_i f_i.
Target to refute Local-S: sum_i f_i > 3d."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
AGENTS = HERE.parent.parent
sys.path.insert(0, str(AGENTS / "qd-p1-w19" / "scripts"))
from vecopt import Pattern, optimize_rank1, span_ranks  # read-only reuse

def f_values(d, active, F):
    """Per-message SDP optimum on rank-1 ray supports (independent messages)."""
    lam = cp.Variable(len(active), nonneg=True)
    cons = []
    for i in sorted(set(a[0] for a in active)):
        idx = [k for k, (ii, b, r) in enumerate(active) if ii == i]
        M = sum(lam[k] * np.outer(F[:, k], F[:, k].conj()) for k in idx)
        # ensure Hermitian for cvxpy
        M = 0.5 * (M + M.H)
        cons.append(M << np.eye(d))
    prob = cp.Problem(cp.Maximize(cp.sum(lam)), cons)
    try:
        prob.solve(solver="CLARABEL")
    except Exception as e:
        return None, str(e)
    if prob.status not in ("optimal", "optimal_inaccurate") or lam.value is None:
        return None, prob.status
    xl = np.asarray(lam.value, float)
    fi = {}
    for i in sorted(set(a[0] for a in active)):
        fi[i] = float(sum(xl[k] for k, (ii, b, r) in enumerate(active) if ii == i))
    return {"sum_f_i": float(sum(fi.values())), "f_i": fi, "status": prob.status}, None

def main():
    t0 = time.time()
    budget = 100.0
    rng = np.random.default_rng(20261221)
    records = []
    best = {"ratio": 0.0}
    configs = [(4, 7), (4, 8), (5, 8), (5, 9)]
    for d, m in configs:
        for trial in range(8):
            if time.time() - t0 > budget:
                break
            # 2 or 3 active columns per message, rank 1
            active = []
            for i in range(m):
                k = int(rng.integers(2, 4))
                cols = sorted(rng.choice(7, size=k, replace=False).tolist())
                for b in cols:
                    active.append((i, int(b), 1))
            pat = Pattern(d, active)
            val, F = optimize_rank1(pat, rng, iters=1200, lr=0.25, restarts=2)
            rec = {"d": d, "m": m, "trial": trial, "n_slots": len(active),
                   "loss": float(val), "feasible": bool(val < 1e-12),
                   "sum_dim_V_i": None, "sum_f_i": None, "ratio_f_over_d": None}
            if rec["feasible"]:
                rec["sum_dim_V_i"] = int(sum(span_ranks(pat, F).values()))
                fout, err = f_values(d, active, F)
                if fout is not None:
                    rec["sum_f_i"] = fout["sum_f_i"]
                    rec["f_i"] = fout["f_i"]
                    rec["ratio_f_over_d"] = fout["sum_f_i"] / d
                    if rec["ratio_f_over_d"] > best["ratio"]:
                        best = {"ratio": rec["ratio_f_over_d"], "record": rec}
            records.append(rec)
            print(json.dumps({k: rec[k] for k in ("d","m","trial","loss","feasible","sum_dim_V_i","sum_f_i","ratio_f_over_d")}), flush=True)
        if time.time() - t0 > budget:
            break
    out = {"target":"sum_i f_i > 3d (refutes Local-S / strip inequality simultaneously)",
           "budget_seconds": budget, "elapsed": time.time()-t0,
           "best_f_over_d": best["ratio"], "best": best.get("record"),
           "num_records": len(records),
           "records": records,
           "note": "light random search only; no violation implies nothing beyond numerical non-finding."}
    p = HERE.parent / "outputs" / "search_CTI.json"
    p.write_text(json.dumps(out, indent=1) + "\n")
    print("BEST", best["ratio"], "records", len(records), "elapsed", round(time.time()-t0,1))

if __name__ == "__main__":
    main()
