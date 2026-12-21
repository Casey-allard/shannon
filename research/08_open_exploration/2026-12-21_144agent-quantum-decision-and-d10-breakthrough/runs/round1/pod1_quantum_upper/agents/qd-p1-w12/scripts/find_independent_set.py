#!/usr/bin/env python3
"""Exact MILP check of alpha(C7 box C7) and an explicit size-10 independent set.

Confusable pairs (closed neighbourhood in C7^2): max(norm7(dx), norm7(dy)) <= 1.
Classical independence number = max set with every pair non-confusable.
Uses scipy.optimize.milp (HiGHS), which is available; no installs.

Writes outputs/independent_set_m10.json only.
"""
from __future__ import annotations
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def norm7(x):
    x %= 7
    return min(x, 7 - x)


def main():
    verts = [(a, b) for a in range(7) for b in range(7)]
    n = 49
    conf = []
    for u in range(n):
        for v in range(u + 1, n):
            dx = verts[v][0] - verts[u][0]
            dy = verts[v][1] - verts[u][1]
            if max(norm7(dx), norm7(dy)) <= 1:
                conf.append((u, v))
    rows = []
    for (u, v) in conf:
        rows += [u, v]
    A = csc_matrix((np.ones(len(rows)), (np.repeat(np.arange(len(conf)), 2), rows)),
                   shape=(len(conf), n))
    cons = LinearConstraint(A, -np.inf, np.ones(len(conf)))
    integrality = np.ones(n)
    bounds = Bounds(np.zeros(n), np.ones(n))
    t0 = time.time()
    res = milp(c=-np.ones(n), constraints=[cons], integrality=integrality, bounds=bounds)
    elapsed = time.time() - t0
    if not res.success:
        out = {"success": False, "message": str(res.message), "elapsed_s": elapsed}
    else:
        x = np.round(res.x).astype(int)
        chosen = [verts[i] for i in range(n) if x[i]]
        # independent verification
        ok = True
        for a in range(len(chosen)):
            for b in range(a + 1, len(chosen)):
                dx = chosen[b][0] - chosen[a][0]
                dy = chosen[b][1] - chosen[a][1]
                if max(norm7(dx), norm7(dy)) <= 1:
                    ok = False
        out = {
            "success": True,
            "status": int(res.status),
            "message": str(res.message),
            "alpha_C7boxC7_milp": int(round(-res.fun)),
            "elapsed_s": elapsed,
            "n_confusable_pairs": len(conf),
            "witness_vertices": chosen,
            "witness_size": len(chosen),
            "witness_independent_verified": ok,
            "note": "alpha(C7 box C7)=10 gives a classical (d=1) feasible m=10 protocol; no classical 11-set exists.",
        }
    (OUT / "independent_set_m10.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
