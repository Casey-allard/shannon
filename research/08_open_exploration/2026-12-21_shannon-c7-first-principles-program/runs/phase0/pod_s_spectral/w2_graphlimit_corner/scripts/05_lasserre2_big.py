#!/usr/bin/env python3
"""Compute rho_2(C5^2) and rho_2(G27) (larger level-2 Lasserre SDPs) if tractable.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error scripts/05_lasserre2_big.py [c5sq|g27]
Outputs: outputs/05_lasserre2_{tag}.json
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = ((np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = 27
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if inter(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def lasserre2(A, solver="CLARABEL"):
    n = A.shape[0]
    t0 = time.time()
    basis = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
    b = len(basis)

    def independent(U):
        for a in range(len(U)):
            for c in range(a + 1, len(U)):
                if A[U[a], U[c]]:
                    return False
        return True

    Ulist = []
    vars_U = {}
    for k in range(5):
        for U in itertools.combinations(range(n), k):
            if independent(U):
                vars_U[U] = cp.Variable()
    print("n", n, "basis", b, "mu vars", len(vars_U), flush=True)

    # collect entries
    entries = []
    for p, S in enumerate(basis):
        for q in range(p, b):
            T = basis[q]
            U = tuple(sorted(set(S) | set(T)))
            if independent(U):
                entries.append((p, q, U))
            else:
                entries.append((p, q, None))
    # M symmetric: cp.Variable symmetric already mirrors
    M = cp.Variable((b, b), symmetric=True)
    cons = [M >> 0]
    for p, q, U in entries:
        if U is None:
            cons.append(M[p, q] == 0)
        else:
            if len(U) == 0:
                cons.append(M[p, q] == 1)
            else:
                cons.append(M[p, q] == vars_U[U])
        if p != q:
            cons.append(M[q, p] == M[p, q])
    # objective: sum_i M[0, index(i,)] where index of (i,) is 1+i
    obj = cp.Maximize(sum(M[0, 1 + i] for i in range(n)))
    prob = cp.Problem(obj, cons)
    print("built in", round(time.time() - t0, 1), "s; solving...", flush=True)
    try:
        val = prob.solve(solver=solver, verbose=False)
        return {
            "value": None if val is None else float(val),
            "status": str(prob.status),
            "solver": solver,
            "seconds": round(time.time() - t0, 2),
            "n": n,
            "moment_matrix": b,
            "num_mu_vars": len(vars_U),
        }
    except Exception as e:
        return {"value": None, "status": "error: " + str(e), "solver": solver, "seconds": round(time.time() - t0, 2), "n": n}


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "c5sq"
    if which == "c5sq":
        A = strong(cycle(5), cycle(5))
        tag = "c5sq"
    elif which == "g27":
        A = build_g27()
        tag = "g27"
    else:
        raise SystemExit("unknown target")
    r = lasserre2(A, "CLARABEL")
    print(tag, r)
    (OUT / f"05_lasserre2_{tag}.json").write_text(json.dumps(r, indent=2))


if __name__ == "__main__":
    main()
