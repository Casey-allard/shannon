#!/usr/bin/env python3
"""Level-2 Lasserre (degree-4 SOS) relaxation for F_n face of the C7 u1 endpoint.

F_n = {p in Delta(Z7^n): Fourier p on all nonzero frequencies in {0,+-1,+-2}^n is 0}.
We work in affine coordinates p(t)=p0+B t (p0=uniform, B rational Fourier basis).
The order-2 moment SDP has monomials degree<=4 in dim 5^n-1.
Calibration: n=1 gives 0.285714... = 2/7, strictly below theta^-1=0.301417.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.linalg import null_space

HERE = Path(__file__).resolve().parent
OUT = HERE / "f_lasserre_results.json"


def compositions(n, deg):
    """All exponent tuples of length n with sum <= deg."""
    out = []
    def rec(pos, left, cur):
        if pos == n - 1:
            for v in range(left + 1):
                out.append(tuple(cur + [v]))
            return
        for v in range(left + 1):
            rec(pos + 1, left - v, cur + [v])
    rec(0, deg, [])
    return out


def face_affine(n):
    xs = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    H = [-2, -1, 0, 1, 2]
    reps, seen = [], set()
    for f in itertools.product(H, repeat=n):
        if not any(f) or f in seen:
            continue
        reps.append(f)
        seen.add(f); seen.add(tuple(-x for x in f))
    tr = np.exp(2j * np.pi * (xs @ np.array(reps).T) / 7)
    A = np.vstack([tr.real.T, tr.imag.T, np.ones((1, len(xs)))])
    b = np.zeros(A.shape[0]); b[-1] = 1.0
    return A, b


def solve_lasserre(n, order=2, solver="SCS", eps=1e-5, maxit=20000):
    A, b = face_affine(n)
    N = 7 ** n
    p0 = np.ones(N) / N
    B = null_space(A)  # N x (N-rank(A)); p0 is a feasible affine origin
    d = B.shape[1]
    print("n", n, "dim", d, "order", order, flush=True)
    mon = compositions(d, 2 * order)
    idx = {t: i for i, t in enumerate(mon)}
    zero = (0,) * d
    y = cp.Variable(len(mon))
    m2 = compositions(d, order)
    mats = np.empty((len(m2), len(m2)), dtype=int)
    for i, a in enumerate(m2):
        for j, bb in enumerate(m2):
            mats[i, j] = idx[tuple(a[k] + bb[k] for k in range(d))]
    M = cp.reshape(y[mats.ravel()], (len(m2), len(m2)), order='C')
    cons = [M >> 0, y[idx[zero]] == 1]
    m1 = compositions(d, order - 1)
    Smat = np.empty((len(m1), len(m1)), dtype=int)
    for i, a in enumerate(m1):
        for j, bb in enumerate(m1):
            Smat[i, j] = idx[tuple(a[k] + bb[k] for k in range(d))]
    for col in range(N):
        # localizing matrix of g_col(t) = p0[col] + sum_l B[col,l] t_l >=0
        expr = p0[col] * cp.reshape(y[Smat.ravel()], (len(m1), len(m1)), order='C')
        for l in range(d):
            if abs(B[col, l]) > 1e-12:
                S1 = np.empty_like(Smat)
                for i in range(len(m1)):
                    for j in range(len(m1)):
                        e = [m1[i][k] + m1[j][k] for k in range(d)]
                        e[l] += 1
                        S1[i, j] = idx[tuple(e)]
                expr = expr + B[col, l] * cp.reshape(y[S1.ravel()], (len(m1), len(m1)), order='C')
        cons.append(expr >> 0)
    # objective ||p0+B t||^2
    E = B.T @ B
    dd = 2 * (B.T @ p0)
    obj = float(p0 @ p0) * y[idx[zero]]
    for l in range(d):
        obj = obj + dd[l] * y[idx[tuple(1 if k == l else 0 for k in range(d))]]
    for l in range(d):
        for m in range(d):
            if abs(E[l, m]) > 1e-14:
                e = [0] * d; e[l] += 1; e[m] += 1
                obj = obj + float(E[l, m]) * y[idx[tuple(e)]]
    prob = cp.Problem(cp.Maximize(obj), cons)
    t0 = time.time()
    prob.solve(solver=solver, eps_abs=eps, eps_rel=eps, max_iters=maxit, verbose=False)
    print("status", prob.status, "val", prob.value, "time", time.time() - t0, flush=True)
    return {"n": n, "order": order, "dim": d, "value": float(prob.value),
            "status": prob.status, "seconds": time.time() - t0, "n_moments": len(mon),
            "moment_matrix_size": len(m2), "localizing_size": len(m1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--order", type=int, default=2)
    ap.add_argument("--solver", default="SCS")
    ap.add_argument("--eps", type=float, default=1e-5)
    ap.add_argument("--maxit", type=int, default=20000)
    a = ap.parse_args()
    rec = solve_lasserre(a.n, a.order, a.solver, a.eps, a.maxit)
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    old[str(a.n)] = rec
    OUT.write_text(json.dumps(old, indent=1) + "\n")
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
