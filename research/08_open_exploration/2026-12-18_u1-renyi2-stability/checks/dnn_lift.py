#!/usr/bin/env python3
"""Upper-bound tests for R_n = max_{p in F_n} ||p||_2^2.

(1) max-atom LP: max p_0 over F_n.  Since sum p=1, ||p||^2 <= max p <= LP value;
    this gives the trivial bound theta^{-n}.
(2) DNN/Shor lift: Y=pp^T relaxed to X in V_n (x) V_n, X PSD, X entrywise >=0,
    1^T X 1 =1; maximize trace X.  This is a valid upper bound and, if strict for
    n=2, would give an all-n tensorized candidate.
We solve n=1,2 (n=3 is larger, not attempted) and save the values.

Requires cvxpy, scipy.  Numerical only, no proof.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "dnn_lift_results.json"
THETA = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))


def face_constraints(n):
    xs = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    H = [-2, -1, 0, 1, 2]
    reps, seen = [], set()
    for f in itertools.product(H, repeat=n):
        if not any(f) or f in seen:
            continue
        reps.append(f)
        seen.add(f)
        seen.add(tuple(-x for x in f))
    trig = np.exp(2j * np.pi * (xs @ np.array(reps).T) / 7)
    A = np.vstack([trig.real.T, trig.imag.T, np.ones((1, len(xs)))])
    b = np.zeros(A.shape[0])
    b[-1] = 1.0
    return A, b, xs


def basis_V(n):
    """Real orthonormal basis of V_n = ker A_n (Fourier support allowed: any coord 3/4)."""
    xs = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    allowed = [f for f in itertools.product(range(7), repeat=n)
               if f == (0,) * n or any(z in (3, 4) for z in f)]
    cols = [np.ones(len(xs)) / np.sqrt(len(xs))]
    seen = set()
    for f in allowed:
        if f == (0,) * n or f in seen:
            continue
        neg = tuple((-z) % 7 for z in f)
        seen.add(f); seen.add(neg)
        cols.append(np.cos(2 * np.pi * (xs @ np.array(f)) / 7))
        cols.append(np.sin(2 * np.pi * (xs @ np.array(f)) / 7))
    B = np.array(cols).T
    Q, _ = np.linalg.qr(B)
    return Q


def main():
    out = {"theta": float(THETA), "theta_inv": float(1 / THETA), "results": {}}
    for n in (1, 2):
        A, b, xs = face_constraints(n)
        c = np.zeros(len(xs)); c[0] = 1.0
        r = linprog(-c, A_eq=A, b_eq=b, bounds=[(0, None)] * len(xs), method="highs")
        max_atom = float(-r.fun)
        Q = basis_V(n)
        d = Q.shape[1]
        G = cp.Variable((d, d), symmetric=True)
        X = Q @ G @ Q.T
        prob = cp.Problem(cp.Maximize(cp.trace(X)), [G >> 0, X >= 0, cp.sum(X) == 1])
        prob.solve(solver="CLARABEL")
        out["results"][str(n)] = {
            "max_atom_LP": max_atom,
            "max_atom_root": float(max_atom ** (1 / n)),
            "theta_minus_n": float(THETA ** (-n)),
            "V_dim": int(d),
            "DNN_lift_value": float(prob.value),
            "DNN_lift_root": float(prob.value ** (1 / n)),
            "DNN_status": prob.status,
        }
        print(n, out["results"][str(n)], flush=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
