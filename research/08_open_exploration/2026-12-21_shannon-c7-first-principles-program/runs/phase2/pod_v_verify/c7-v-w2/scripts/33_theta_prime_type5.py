#!/usr/bin/env python3
"""Independent check of w1's finite-level Schrijver theta-prime separation on the
uniform C5 type class T_U^5 (words of length 5 that are permutations of (0,1,2,3,4);
N=120, degree 24, edges 720).  Computes full theta SDP and Schrijver theta' SDP
(X PSD, X>=0 entrywise, X_ij=0 on edges, tr X=1) with CLARABEL/SCS, and
theta/theta' roots; compares to w1: theta~30, theta'~29.0018117, alpha=25.
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

import cvxpy as cp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def build():
    V = list(itertools.permutations(range(5)))
    N = len(V)
    A = np.zeros((N, N), dtype=np.int8)
    for i in range(N):
        for j in range(i + 1, N):
            ok = True
            for a, b in zip(V[i], V[j]):
                if a == b:
                    continue
                d = (a - b) % 5
                if d not in (1, 4):
                    ok = False
                    break
            if ok:
                A[i, j] = A[j, i] = 1
    return V, A


def solve_theta(A, nonneg=False, solver="CLARABEL"):
    n = len(A)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if nonneg:
        cons.append(X >= 0)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    p.solve(solver=solver)
    return {"value": None if p.value is None else float(p.value), "status": str(p.status),
            "seconds": round(time.time() - t0, 2), "solver": solver}


def main():
    V, A = build()
    N = len(A)
    print("H_5(U): N", N, "edges", int(A.sum() // 2), "degree", int(A.sum(axis=1)[0]), flush=True)
    out = {"N": N, "edges": int(A.sum() // 2), "degree": int(A.sum(axis=1)[0]), "runs": {}}
    for solver in ["SCS"]:
        r = solve_theta(A, nonneg=False, solver=solver)
        out["runs"]["theta_" + solver] = r
        print("theta", solver, r, flush=True)
        r2 = solve_theta(A, nonneg=True, solver=solver)
        out["runs"]["theta_prime_" + solver] = r2
        print("theta'", solver, r2, flush=True)
    # roots
    for key, rec in out["runs"].items():
        if rec["value"]:
            rec["root"] = rec["value"] ** (1.0 / 5.0)
    out["theta_roots"] = {k: v.get("root") for k, v in out["runs"].items()}
    with open(os.path.join(OUT, "33_theta_prime_type5.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
