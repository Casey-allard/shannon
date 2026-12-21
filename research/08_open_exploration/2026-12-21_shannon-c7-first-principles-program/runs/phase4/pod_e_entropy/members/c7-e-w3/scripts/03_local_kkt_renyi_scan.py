#!/usr/bin/env python3
"""Phase 4 (c7-e-w3): local KKT/SOSC scan at s=3/5 for RENYI(3/2) and TRMI(1/8).

Same read-only phase-0 helpers as phase2's 03_local_kkt_scan.  For each distinct
local KKT/SOSC point compute:
  TRMI ratio = n Delta / I_q
  RENYI(3/2) ratio = 8 n Delta / D_{3/2}, D_{3/2}=2 ln(p^T W_t^{ox n}p / m^{3/2}), t=s^{3/2}.
Outputs outputs/03_local_kkt_renyi_scan.json.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W1S = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"
sys.path.insert(0, str(W1S))
from entropy_lib import tensor_W, features
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

S = 0.6
T = S ** 1.5


def scan(n, s, nrand, nsparse, seed, iters=4000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n)
    Wt = tensor_W(T, n)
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
        Sp, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, Sp)
        if lam[0] < -1e-7 or lam[1] < -1e-7:
            continue
        key = tuple(Sp)
        if key not in res or m < res[key]["m"]:
            res[key] = dict(m=float(m), p=pf, S=Sp)
    rows = []
    for d in res.values():
        f = features(d["p"], s, n)
        E15 = float(d["p"] @ (Wt @ d["p"]))
        D15 = 2.0 * math.log(E15 / (d["m"] ** 1.5))
        nd = n * f["Delta"]
        qx = f["qx"]; Lam = f["Lambda"]; m = f["m"]; L = -math.log(m); eta = 1.0 - qx
        if n == 1:
            fac = qx + eta * math.sqrt(s)
        else:
            mu = n * Lam / eta if eta > 1e-300 else 1.0
            theta = min(1.0, max(0.0, (mu - 1.0) / (n - 1.0)))
            fac = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** (n / 2.0))
        LP_B = L + 2.0 * math.log(fac)
        rows.append(dict(m=d["m"], support_size=len(d["S"]),
                         Delta=f["Delta"], Iq=f["Iq"], nDelta=nd,
                         E15=E15, D15=D15, qx=qx, Lambda=Lam,
                         TRMI_ratio=nd / f["Iq"] if f["Iq"] > 0 else None,
                         RENYI15_ratio=(8.0 * nd / D15) if D15 > 0 else None,
                         LP_factor=fac, LP_B=LP_B, LP_margin=8.0 * nd - LP_B,
                         TRMI_1_8_holds=bool(f["Delta"] >= (1.0 / 8.0) * f["Iq"] / n),
                         RENYI15_holds=bool(8.0 * nd >= D15),
                         LP_criterion_holds=bool(8.0 * nd >= LP_B)))
    rows.sort(key=lambda r: r["RENYI15_ratio"] if r["RENYI15_ratio"] is not None else 9e9)
    r15 = [r["RENYI15_ratio"] for r in rows if r["RENYI15_ratio"] is not None]
    return dict(n=n, s=s, n_starts=len(starts), n_distinct_local_KKT=len(rows),
                min_RENYI15_ratio=min(r15) if r15 else None,
                at_min_RENYI15_m=rows[0]["m"] if rows else None,
                n_RENYI15_violations=sum(1 for r in rows if not r["RENYI15_holds"]),
                min_TRMI_ratio=min(r["TRMI_ratio"] for r in rows if r["TRMI_ratio"] is not None),
                n_TRMI_violations=sum(1 for r in rows if not r["TRMI_1_8_holds"]),
                min_LP_margin=min(r["LP_margin"] for r in rows),
                n_LP_criterion_violations=sum(1 for r in rows if not r["LP_criterion_holds"]),
                rows_sorted_by_RENYI15=rows)


out = []
for n, s, nr, ns, seed in [(2, 0.6, 100, 160, 101), (3, 0.6, 25, 45, 202)]:
    t0 = time.time()
    rec = scan(n, s, nr, ns, seed)
    rec["wall_seconds"] = round(time.time() - t0, 2)
    out.append(rec)
    print("n=%d local=%d min RENYI15=%s viol=%d min TRMI=%s viol=%d minLPmargin=%.6f LPviol=%d wall=%.1fs" % (
        n, rec["n_distinct_local_KKT"], rec["min_RENYI15_ratio"], rec["n_RENYI15_violations"],
        rec["min_TRMI_ratio"], rec["n_TRMI_violations"], rec["min_LP_margin"],
        rec["n_LP_criterion_violations"], rec["wall_seconds"]), flush=True)
with open(OUT / "03_local_kkt_renyi_scan.json", "w") as f:
    json.dump(out, f, indent=1)
