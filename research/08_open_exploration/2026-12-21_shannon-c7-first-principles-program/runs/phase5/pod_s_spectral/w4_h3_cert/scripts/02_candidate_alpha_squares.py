#!/usr/bin/env python3
"""Phase 5 / w4: exact alpha(G), theta(G) and alpha(G^2) for candidate small graphs.

For each graph we record:
  - alpha(G) via HiGHS MILP,
  - theta(G) via CLARABEL SDP (as a rigorous upper bound on rho2(G); rho2<=theta),
  - alpha(G^2) via HiGHS MILP with time limit.
Then lower bound on H3 constant C >= alpha(G^2)/rho2_upper(G)^2, using:
  * proved rho2=alpha for C5, C7 (exact certificates prior),
  * if theta(G)=alpha(G) to solver tolerance, rho2(G)=alpha(G) (sandwich),
  * otherwise rho2(G)<=theta(G) (weaker labelled bound).
"""
from __future__ import annotations

import json
import math
import pathlib
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "02_candidate_alpha_squares.json"


def complement(A):
    n = A.shape[0]
    return (np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A).astype(int)


def strong(A, B):
    nA, nB = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int))
            - np.eye(nA * nB, dtype=int)).astype(int)


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def petersen():
    V = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(V)
    A = np.zeros((n, n), dtype=int)
    for a in range(n):
        for b in range(a + 1, n):
            if len(set(V[a]) & set(V[b])) == 0:
                A[a, b] = A[b, a] = 1
    return A


def kg(n, k=2):
    import itertools
    V = list(itertools.combinations(range(n), k))
    m = len(V)
    A = np.zeros((m, m), dtype=int)
    for a in range(m):
        for b in range(a + 1, m):
            if len(set(V[a]) & set(V[b])) == 0:
                A[a, b] = A[b, a] = 1
    return A


def mycielski(A):
    n = A.shape[0]
    m = 2 * n + 1
    B = np.zeros((m, m), dtype=int)
    B[:n, :n] = A
    # twin copy u' adjacent to neighbors of u
    B[n:2 * n, :n] = A
    B[:n, n:2 * n] = A
    B[2 * n, n:2 * n] = 1
    B[n:2 * n, 2 * n] = 1
    return B


def paley13():
    q = 13
    residues = next(iter([{1, 3, 4, 9, 10, 12}]))
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in residues:
                A[i, j] = A[j, i] = 1
    return A


def rook3():
    # Paley(9) is isomorphic to the 3x3 rook graph L2(3)
    V = [(i, j) for i in range(3) for j in range(3)]
    A = np.zeros((9, 9), dtype=int)
    for a in range(9):
        for b in range(a + 1, 9):
            if V[a][0] == V[b][0] or V[a][1] == V[b][1]:
                A[a, b] = A[b, a] = 1
    return A


def alpha_theta(A, time_limit=30.0):
    n = A.shape[0]
    rows = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(rows), n), dtype=float)
    for r, (i, j) in enumerate(rows):
        M[r, i] = 1.0; M[r, j] = 1.0
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(rows))),
               options={"mip_rel_gap": 0.0, "time_limit": time_limit})
    elapsed = time.time() - t0
    if res.status == 0 and res.x is not None:
        x = res.x
        vals = [i for i in range(n) if x[i] > 0.5]
        indep = all(A[i, j] == 0 for i in vals for j in vals if i != j)
        return {"status": int(res.status), "value": int(round(-res.fun)), "seconds": elapsed,
                "witness_size": len(vals), "witness_independent": bool(indep)}
    return {"status": int(res.status), "value": None, "seconds": elapsed, "message": str(res.message)}


def theta_sdp(A, solver="CLARABEL"):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        prob.solve(solver=solver, verbose=False)
        return {"status": prob.status, "value": float(prob.value)}
    except Exception as ex:
        return {"status": "error", "error": str(ex)}


def main():
    graphs = {}
    graphs["C5"] = cycle(5)
    graphs["C7"] = cycle(7)
    graphs["C7bar"] = complement(cycle(7))
    graphs["C9"] = cycle(9)
    graphs["C11"] = cycle(11)
    graphs["Petersen"] = petersen()
    G = mycielski(cycle(5))
    graphs["Groetzsch"] = G
    graphs["Groetzsch_complement"] = complement(G)
    graphs["Paley9_rook3"] = rook3()
    graphs["Paley13"] = paley13()
    graphs["KG6_2"] = kg(6, 2)

    out = {"graphs": {}, "notes": "All alpha values exact MILP optimal; theta numeric CLARABEL SDP upper bound; rho2<=theta proved."}
    for name, A in graphs.items():
        n = A.shape[0]
        print("processing", name, "n", n, flush=True)
        a = alpha_theta(A, time_limit=30.0)
        th = theta_sdp(A)
        A2 = strong(A, A)
        a2 = alpha_theta(A2, time_limit=45.0)
        thval = th.get("value")
        # choose rho2 upper and label
        if name == "C5":
            rho_ub, label = 2.0, "exact_rational_cert_prior"
        elif name == "C7":
            rho_ub, label = 3.0, "exact_rational_cert_prior"
        elif thval is not None and a["value"] is not None and abs(thval - a["value"]) < 1e-5:
            rho_ub, label = float(a["value"]), "sandwich_alpha<=rho2<=theta=alpha"
        else:
            rho_ub, label = thval, "sdp_theta_upper_only"
        bound = None
        if a2["value"] is not None and rho_ub is not None:
            bound = a2["value"] / (rho_ub ** 2)
        out["graphs"][name] = {
            "n": n, "edges": int(A.sum() // 2), "degree_range": [int(A.sum(axis=1).min()), int(A.sum(axis=1).max())],
            "alpha_G": a, "theta_G": th, "alpha_G2": a2,
            "rho2_upper_used": rho_ub, "rho2_upper_label": label,
            "C_lower_bound": bound,
        }
        print(name, "alpha", a.get("value"), "theta", thval, "alpha2", a2.get("value"), "C>=", bound, flush=True)
    # record C5, C7 exact baseline
    out["baseline_exact"] = {"C5": {"alpha_G": 2, "rho2_G": 2, "alpha_G2": 5, "C_lower": 1.25},
                             "C7": {"alpha_G": 3, "rho2_G": 3, "alpha_G2": 10, "C_lower": 10.0 / 9.0}}
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
