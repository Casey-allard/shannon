#!/usr/bin/env python3
"""MILP-based discovery for rank-1 cyclic torus packings (scipy HiGHS).

Formulation (exact reduction proved in report):
  variables x_c in {0,1} for c=1..M-1
  for each t=1..M-1: sum_{c : cyc_dist_M(t*c) >= r} x_c >= 1,   r=ceil(2M/7)
  sum_c x_c <= d
Any integer solution gives selected c's; if gcd(M, selected)=1 the generated
subgroup has exact order M and yields a valid packing of M points.
MILP infeasibility is numerical evidence only; feasibility is exactly checked
afterwards with Fraction verification.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from math import gcd

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix


def r_of(M):
    return (2 * M + 6) // 7


def mask_matrix(M):
    r = r_of(M)
    t = np.arange(1, M, dtype=np.int64)
    c = np.arange(1, M, dtype=np.int64)
    P = (t[:, None] * c[None, :]) % M
    dd = np.minimum(P, M - P)
    good = (dd >= r)  # (M-1) x (M-1), row t-1, col c-1
    return r, good


def solve_M(M, d, time_limit=60.0):
    t0 = time.time()
    r, good = mask_matrix(M)
    n = M - 1
    # constraints: rows 0..M-2 coverage >=1 ; last row sum <= d
    A = np.zeros((M, n), dtype=np.float64)
    A[: M - 1, :] = good.T.astype(np.float64)  # constraint t: sum_c good[t,c] x_c
    A[M - 1, :] = 1.0
    lb = np.ones(M)
    lb[M - 1] = -np.inf
    ub = np.full(M, np.inf)
    ub[M - 1] = d
    cobj = np.zeros(n)
    cons = LinearConstraint(csc_matrix(A), lb, ub)
    res = milp(c=cobj, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons,
               options={"time_limit": time_limit, "presolve": True})
    dt = time.time() - t0
    out = {"M": M, "d": d, "r": r, "status": int(res.status),
           "message": str(res.message), "t": dt}
    if res.x is not None:
        sel = [int(j) + 1 for j in np.nonzero(res.x > 0.5)[0]]
        out["selected"] = sel
        out["nsel"] = len(sel)
        g = 0
        for c in sel:
            g = gcd(g, c)
        g = gcd(g, M)
        out["gcd_selected"] = g
        out["exact_order"] = M // g
        out["gcd_ok"] = (g == 1)
        # direct check of coverage
        cov = np.zeros(M - 1, dtype=bool)
        for c in sel:
            cov |= good[:, c - 1]
        out["coverage_exact"] = bool(cov.all())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--M", type=int, required=True)
    ap.add_argument("--time_limit", type=float, default=60.0)
    args = ap.parse_args()
    res = solve_M(args.M, args.d, args.time_limit)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
