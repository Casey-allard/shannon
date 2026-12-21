#!/usr/bin/env python3
"""Numerical calibration of the two candidate constructions.

A. Angle-threshold theta corner C_t(G)  (constraint <u_v,u_w> <= t on NON-edges of G).
   For vertex-transitive G, f_t(G) = 1 / max geo mean over C_t(G), computed by a
   log-det / exponential-cone SDP:
       maximize (2/n) sum_v log g_v
       s.t. [[X, g], [g^T, 1]] >= 0,  X_ii = 1,  X_ij <= t for non-edges ij of G.
B. Level-2 Lasserre (degree-4 SOS) bound rho_2(G) on alpha(G):
       moment matrix indexed by subsets of size <= 2, M_{S,T}=mu(S union T),
       zero if S union T is not independent, M >= 0, maximize sum_v mu({v}).

Outputs: outputs/02_candidate_corners.json
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

SQRT5 = math.sqrt(5.0)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))
    M = (M > 0).astype(int)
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
    # self-check SRG(27,10,1,5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A @ A
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return A


# ---------------------------------------------------------------------------
# A. angle-threshold theta corner
# ---------------------------------------------------------------------------
def angle_theta_value(G: np.ndarray, t: float, solver: str = "CLARABEL"):
    """f_t(G) = 1 / max geo mean over C_t(G).  Constraint graph = non-edges of G."""
    C = complement(G)  # edges of C = non-edges of G = constraint pairs
    n = G.shape[0]
    g = cp.Variable(n, nonneg=True)
    X = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([[X, g[:, None]], [g[None, :], np.ones((1, 1))]])
    cons = [M >> 0, cp.diag(X) == 1]
    for i, j in np.argwhere(np.triu(C, 1) > 0):
        cons.append(X[i, j] <= t)
    prob = cp.Problem(cp.Maximize((2.0 / n) * cp.sum(cp.log(g))), cons)
    try:
        val = prob.solve(solver=solver)
        if val is None or prob.status not in ("optimal", "optimal_inaccurate"):
            return {"value": None, "status": str(prob.status), "solver": solver}
        return {"value": float(math.exp(-val)), "status": str(prob.status), "solver": solver}
    except Exception as e:  # pragma: no cover
        return {"value": None, "status": "error: " + str(e), "solver": solver}


# ---------------------------------------------------------------------------
# B. level-2 Lasserre bound rho_2
# ---------------------------------------------------------------------------
def lasserre2(A: np.ndarray, solver: str = "CLARABEL", verbose: bool = False):
    n = A.shape[0]
    adj = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]

    def independent(U):
        U = list(U)
        for a in range(len(U)):
            for b in range(a + 1, len(U)):
                if A[U[a], U[b]]:
                    return False
        return True

    basis = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
    bidx = {S: k for k, S in enumerate(basis)}
    b = len(basis)
    vars_U = {}
    for k in range(0, 5):
        for U in itertools.combinations(range(n), k):
            if independent(U):
                vars_U[tuple(U)] = cp.Variable()

    def mu(U):
        U = tuple(sorted(set(U)))
        if len(U) == 0:
            return 1.0
        return vars_U[U]

    M = cp.Variable((b, b), symmetric=True)
    cons = [M >> 0]
    for p, S in enumerate(basis):
        for q in range(p, b):
            T = basis[q]
            U = tuple(sorted(set(S) | set(T)))
            if not independent(U):
                cons.append(M[p, q] == 0)
            else:
                cons.append(M[p, q] == mu(U))
            if p != q:
                cons.append(M[q, p] == M[p, q])
    obj = cp.Maximize(sum(M[0, bidx[(i,)]] for i in range(n)))
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=solver, verbose=verbose)
        dt = time.time() - t0
        return {
            "value": None if val is None else float(val),
            "status": str(prob.status),
            "solver": solver,
            "seconds": round(dt, 3),
            "n": n,
            "moment_matrix": b,
            "num_mu_vars": len(vars_U),
        }
    except Exception as e:  # pragma: no cover
        return {"value": None, "status": "error: " + str(e), "solver": solver, "seconds": round(time.time() - t0, 3)}


def main():
    res = {"constants": {"sqrt5": SQRT5, "theta_C7": THETA_C7}}

    # ---------------- A. angle-threshold theta corner -----------------------
    C5, C7 = cycle(5), cycle(7)
    G27 = build_g27()
    ts = [0.0, 0.001, 0.01, 0.05, -0.001, -0.01, -0.05]
    res["angle_theta"] = {}
    for name, G in [("C5", C5), ("C7", C7), ("G27", G27)]:
        rows = {}
        for t in ts:
            r = angle_theta_value(G, t, "CLARABEL")
            # cross-check the important endpoints with a second solver
            if t in (0.0, 0.001, 0.01):
                r["SCS_value"] = angle_theta_value(G, t, "SCS")["value"]
            rows[str(t)] = r
        res["angle_theta"][name] = rows
        print("angle_theta", name, {t: (None if rows[str(t)]["value"] is None else round(rows[str(t)]["value"], 7)) for t in ts})

    # ---------------- B. level-2 Lasserre on small graphs -------------------
    res["lasserre2"] = {}
    small = {"C5": C5, "C7": C7, "K2": np.ones((2, 2), dtype=int) - np.eye(2, dtype=int),
             "Kbar2": np.zeros((2, 2), dtype=int)}
    # K_n, Kbar_n for n=1..5, C4, C6, path P3
    for n in range(1, 6):
        K = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
        Kb = np.zeros((n, n), dtype=int)
        small[f"K{n}"] = K
        small[f"Kbar{n}"] = Kb
    small["C4"] = cycle(4)
    small["C6"] = cycle(6)
    P3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=int)
    small["P3"] = P3
    for name, G in small.items():
        r = lasserre2(G, "CLARABEL")
        res["lasserre2"][name] = r
        print("lasserre2", name, None if r["value"] is None else round(r["value"], 6), r["status"])

    (OUT / "02_candidate_corners.json").write_text(json.dumps(res, indent=2))
    print("wrote", OUT / "02_candidate_corners.json")


if __name__ == "__main__":
    main()
