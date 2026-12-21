#!/usr/bin/env python3
"""PO-1b exploration: alternating search for product-validity violations of the
POD1C c=0.30685 corner.

For G,H, computes a local maximum of
    Phi(b,b') = max_{I independent in G boxtimes H} sum_{(i,j) in I} b_i b'_j
over b in C(G), b' in C(H).
A value > 1 refutes C(G) tensor C(H) subset STAB(G boxtimes H)^circ.
"""
from __future__ import annotations

import json
import math
import sys

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

C = 0.30685
X = 1.0 / C
Y = 7.0 * C


def cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    return A


def path(n):
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def petersen():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10))
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1.0
    return A


def complement(A):
    n = len(A)
    return np.ones((n, n)) - np.eye(n) - A


def strong(A, B):
    n, m = len(A), len(B)
    N = np.kron(np.eye(n) + A, np.eye(m) + B) - np.eye(n * m)
    return np.where(N > 0.5, 1.0, 0.0)


GRAPHS = {
    "P3": path(3),
    "C4": cycle(4),
    "C5": cycle(5),
    "P6": path(6),
    "C7": cycle(7),
    "Cbar7": complement(cycle(7)),
    "C9": cycle(9),
    "Pet": petersen(),
}


def theta_support(w, A, sum_cap=None):
    """max_{a in TH(A), (optional sum_cap)} w.a, via GLS SDP."""
    w = np.asarray(w, dtype=float)
    N = len(A)
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] > 0]
    Xv = cp.Variable((N + 1, N + 1), symmetric=True)
    a = cp.diag(Xv)[1:]
    cons = [Xv >> 0, Xv[0, 0] == 1.0, Xv[0, 1:] == a, a >= 0]
    if edges:
        ii = [i + 1 for i, j in edges]
        jj = [j + 1 for i, j in edges]
        cons.append(Xv[ii, jj] == 0)
    if sum_cap is not None:
        cons.append(cp.sum(a) <= sum_cap)
    prob = cp.Problem(cp.Maximize(w @ a), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta support status {prob.status}")
    return float(prob.value), np.maximum(np.array(a.value, dtype=float), 0.0)


def body_support(Gname, w):
    """Support function of the Round-1 corner C(G) for a nonnegative weight w."""
    w = np.asarray(w, dtype=float)
    if Gname == "C7":
        v_th, a_th = theta_support(w, GRAPHS["Cbar7"])
        v_b = C * float(np.sum(w))
        if v_b >= v_th:
            return v_b, C * np.ones(7)
        return v_th, a_th
    if Gname == "Cbar7":
        return theta_support(w, GRAPHS["C7"], sum_cap=X)
    if Gname == "C5":
        return theta_support(w, complement(GRAPHS["C5"]))
    return theta_support(w, complement(GRAPHS[Gname]))


def mwis(A, w):
    """Maximum weight independent set of graph adjacency A with vertex weights w."""
    n = len(A)
    w = np.asarray(w, dtype=float)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    if not edges:
        return float(np.sum(w)), np.ones(n)
    # vars z_0..z_{n-1} in [0,1], integrality=1
    rows = []
    lb = []
    ub = []
    for i, j in edges:
        row = np.zeros(n)
        row[i] = row[j] = 1.0
        rows.append(row)
        lb.append(-np.inf)
        ub.append(1.0)
    Acon = np.array(rows)
    res = milp(
        c=-w,
        constraints=LinearConstraint(Acon, lb, ub),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
    )
    if not res.success:
        raise RuntimeError("milp failed: " + str(res.message))
    z = np.round(res.x).astype(int)
    return float(w @ z), z


def search_pair(Gname, Hname, n_starts=3, n_outer=4, seed=0):
    rng = np.random.default_rng(seed)
    AG, AH = GRAPHS[Gname], GRAPHS[Hname]
    AS = strong(AG, AH)
    nG, nH = len(AG), len(AH)
    best = (-1.0, None, None, None)
    # candidate starts for b: uniform-ish and random theta support optimizers
    starts = []
    for _ in range(n_starts):
        # pick a random nonnegative linear objective and get an extreme-ish point
        wg = rng.exponential(1.0, nG)
        _, b0 = body_support(Gname, wg)
        wh = rng.exponential(1.0, nH)
        _, b0h = body_support(Hname, wh)
        starts.append((b0, b0h))
    # also deterministic: max-sum theta vectors
    _, bG = body_support(Gname, np.ones(nG))
    _, bH = body_support(Hname, np.ones(nH))
    starts.append((bG, bH))
    for b, bp in starts:
        val_prev = -1
        for _ in range(n_outer):
            w2 = np.empty(nG * nH)
            for i in range(nG):
                for j in range(nH):
                    w2[i * nH + j] = b[i] * bp[j]
            alpha_w, z = mwis(AS, w2)
            obj = float(b @ (z.reshape(nG, nH) @ bp))
            if alpha_w > best[0]:
                best = (alpha_w, b.copy(), bp.copy(), z.copy())
            # alternating optimization for fixed I = z
            Z = z.reshape(nG, nH).astype(float)
            for _ in range(6):
                v = Z @ bp  # weights on G
                _, b = body_support(Gname, v)
                u = Z.T @ b  # weights on H
                _, bp = body_support(Hname, u)
            obj2 = float(b @ (Z @ bp))
            if obj2 > best[0]:
                best = (obj2, b.copy(), bp.copy(), z.copy())
            if abs(obj2 - val_prev) < 1e-9:
                break
            val_prev = obj2
    return best


def main():
    pairs = [
        ("C7", "C7"),
        ("C7", "Cbar7"),
        ("Cbar7", "Cbar7"),
        ("C5", "C7"),
        ("C5", "Cbar7"),
        ("C7", "P6"),
        ("Cbar7", "P6"),
        ("C9", "Cbar7"),
        ("C9", "C7"),
        ("Pet", "Cbar7"),
        ("C5", "C5"),
        ("P6", "P6"),
    ]
    out = {}
    for G, H in pairs:
        print("searching", G, H, file=sys.stderr, flush=True)
        val, b, bp, z = search_pair(G, H)
        out[f"{G}|{H}"] = {
            "max_expected": val,
            "b": None if b is None else [float(x) for x in b],
            "bp": None if bp is None else [float(x) for x in bp],
            "I": None if z is None else [[i, j] for k, v in enumerate(z) if v for i, j in [(k // len(bp), k % len(bp))]],
        }
        print(G, H, "=>", val, flush=True)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
