#!/usr/bin/env python3
"""Phase 2 (c7-e-w3): extended local KKT/SOSC scan for TRMI(1/8) at s=3/5.

Uses the read-only phase-0 c7-e-w1 optimizer helpers (projected_gradient,
polish_kkt, tangent_hessian_min, features) and writes only into this member's
outputs/.  A local KKT point (not global) with Delta < (1/8) Iq/n would show that
TRMI(1/8) cannot be proved from stationarity + second-order conditions alone.
"""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W1S = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"
sys.path.insert(0, str(W1S))
import numpy as np
from entropy_lib import tensor_W, features
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min


def scan(n, s, nrand, nsparse, seed, iters=4000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n)
    N = 7 ** n
    starts = [rng.dirichlet(np.ones(N)) for _ in range(nrand)]
    for _ in range(nsparse):
        k = int(rng.integers(5, min(N, 250)))
        idx = rng.choice(N, size=k, replace=False)
        v = np.zeros(N)
        v[idx] = rng.dirichlet(np.ones(k))
        starts.append(v)
    res = {}
    for p0 in starts:
        p, _ = projected_gradient(W, p0, iters=iters)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, S)
        if lam[0] < -1e-7 or lam[1] < -1e-7:
            continue
        key = tuple(S)
        if key not in res or m < res[key]["m"]:
            res[key] = dict(m=float(m), p=pf, S=S)
    rows = []
    for d in res.values():
        f = features(d["p"], s, n)
        rows.append(dict(m=d["m"], support_size=len(d["S"]),
                         Delta=f["Delta"], Iq=f["Iq"], Iq_over_n=f["Iq"] / n,
                         ratio_TRMI=f["Delta"] / (f["Iq"] / n),
                         TRMI_1_8_holds=bool(f["Delta"] >= (1.0 / 8.0) * f["Iq"] / n)))
    rows.sort(key=lambda r: r["ratio_TRMI"])
    return dict(n=n, s=s, n_starts=len(starts), n_distinct_local_KKT=len(rows),
                min_ratio_TRMI=rows[0]["ratio_TRMI"] if rows else None,
                at_min_ratio_m=rows[0]["m"] if rows else None,
                n_TRMI_1_8_violations=sum(1 for r in rows if not r["TRMI_1_8_holds"]),
                rows_sorted_by_ratio_TRMI=rows)


out = []
for n, s, nr, ns, seed in [(2, 0.6, 100, 160, 101), (3, 0.6, 25, 45, 202)]:
    t = time.time()
    rec = scan(n, s, nr, ns, seed)
    rec["wall_seconds"] = round(time.time() - t, 2)
    out.append(rec)
    print("n=%d local KKT=%d min TRMI ratio=%s (m=%s) violations=%d wall=%.1fs" % (
        n, rec["n_distinct_local_KKT"], rec["min_ratio_TRMI"], rec["at_min_ratio_m"],
        rec["n_TRMI_1_8_violations"], rec["wall_seconds"]), flush=True)
with open(OUT / "03_local_kkt_scan.json", "w") as f:
    json.dump(out, f, indent=1)
