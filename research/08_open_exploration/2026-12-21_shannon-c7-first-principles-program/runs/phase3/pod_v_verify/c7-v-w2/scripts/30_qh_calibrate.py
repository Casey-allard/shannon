#!/usr/bin/env python3
"""Phase-2 c7-v-w2 independent calibration of the eight 49-vertex quotient graphs
Q_H (Pod L phase-1 target).  Q_H is the normal Cayley graph on Z7^2 with
connection set S_H = { reduce_{(1,b,c)}(x) : x in {0,+-1}^3 minus {0} }, bc=+-1 mod 7;
degree 26.  Pod L: theta(Q_H)=theta(C7)^3/7, alpha(Q_H)=4 exact; if
Theta(Q_H)=theta(Q_H) then Theta(C7)=theta.

Independently computes: |S_H|, degree, Lovasz theta SDP, exact alpha (HiGHS MILP),
spectrum, theta^3/7 value, and the greedy 16-set in Q_H^2 (optional).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
B_LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]


def reduce_line(x, B):
    c = int(x[0]) % 7
    return ((int(x[1]) - c * B[1]) % 7, (int(x[2]) - c * B[2]) % 7)


def quotient_S(B):
    S = set()
    for x in itertools.product((6, 0, 1), repeat=3):
        if all(v == 0 for v in x):
            continue
        S.add(reduce_line(x, B))
    return sorted(S)


def build_Q(B):
    S = quotient_S(B)
    verts = list(itertools.product(range(7), repeat=2))
    idx = {v: i for i, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=int)
    Sset = set(S)
    for i, v in enumerate(verts):
        for j in range(49):
            if i == j:
                continue
            d = ((verts[j][0] - v[0]) % 7, (verts[j][1] - v[1]) % 7)
            if d in Sset:
                A[i, j] = 1
    return S, A


def theta_sdp(A, solver="CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    p.solve(solver=solver)
    return float(p.value), str(p.status)


def alpha_milp(A, time_limit=120.0):
    n = A.shape[0]
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(E), n))
    for r, (i, j) in enumerate(E):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf * np.ones(len(E)), np.ones(len(E))),
               options={"mip_rel_gap": 0.0, "time_limit": time_limit})
    return {"value": None if res.x is None else int(round(-res.fun)), "status": int(res.status),
            "message": str(res.message)[:80]}


def main():
    print("THETA7 =", THETA7, "theta^3/7 =", THETA7 ** 3 / 7)
    res = {"theta7": THETA7, "theta3_over_7": THETA7 ** 3 / 7, "lines": []}
    for B in B_LINES:
        t0 = time.time()
        S, A = build_Q(B)
        deg = int(A.sum(axis=1)[0])
        assert A.sum(axis=1).min() == A.sum(axis=1).max() == 26
        th, st = theta_sdp(A)
        al = alpha_milp(A, 60.0)
        ev = np.linalg.eigvalsh(A.astype(float))
        rec = {"H_generator": list(B), "S_size": len(S), "degree": deg,
               "theta_sdp": th, "theta_status": st, "theta_theory": THETA7 ** 3 / 7,
               "abs_diff_theta_theory": abs(th - THETA7 ** 3 / 7),
               "alpha_milp": al, "spec_min": float(ev.min()), "spec_max": float(ev.max()),
               "seconds": round(time.time() - t0, 2)}
        res["lines"].append(rec)
        print("H", B, "|S|", len(S), "deg", deg, "theta", round(th, 9), st,
              "theta-theory", "%.2e" % (th - THETA7 ** 3 / 7),
              "alpha", al["value"], al["status"], flush=True)
    with open(os.path.join(OUT, "30_qh_calibration.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
