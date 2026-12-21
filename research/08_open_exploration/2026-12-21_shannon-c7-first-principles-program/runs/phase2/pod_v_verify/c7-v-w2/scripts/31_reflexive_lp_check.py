#!/usr/bin/env python3
"""Independent check of the Pod S phase-2 lead LP over reflexive-hom-density monomials.

Claim under audit: for f(G)=prod_F t(F,G^refl)^{e_F} with
t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}, F in {K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4},
any exponent vector satisfying f(G)>=alpha(G) on the 20-graph testbench and the
edgeless growth condition has f(C7)>=3.5 > theta(C7).  Hence no strict engine
of this monomial family on this F-list.

This script builds the graphs, hom densities (exact integer hom counts), exact
alpha (HiGHS MILP via scipy), solves the LP with independent code (scipy HiGHS)
and reports optimum, exponent vector and dual marginals.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def cycle(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def path(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complete_bipartite(a, b):
    A = np.zeros((a + b, a + b), dtype=np.int64)
    A[:a, a:] = 1
    A[a:, :a] = 1
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    return np.kron(np.eye(n, dtype=np.int64) + A, np.eye(m, dtype=np.int64) + B) - np.eye(n * m, dtype=np.int64)


def petersen():
    V = list(itertools.combinations(range(5), 2))
    n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if i != j and not (set(V[i]) & set(V[j])):
                A[i, j] = 1
    return A


def alpha_milp(A, tl=30.0):
    n = A.shape[0]
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(E), n))
    for r, (i, j) in enumerate(E):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf * np.ones(len(E)), np.ones(len(E))),
               options={"mip_rel_gap": 0.0, "time_limit": tl})
    x = np.round(res.x).astype(int) if res.x is not None else None
    ok = False
    if x is not None:
        ok = all(not (x[i] and x[j]) for i, j in E)
    return int(round(-res.fun)) if res.x is not None else None, int(res.status), ok


def hom_counts(F, A):
    """Exact integer hom(F, G^refl) for the 9 F graph types."""
    n = A.shape[0]
    M = np.eye(n, dtype=np.int64) + A
    ones = np.ones(n, dtype=np.int64)
    name = F
    if name == "K2":
        return int(M.sum())
    if name == "P3":
        return int(ones @ M @ M @ ones)
    if name == "K3":
        return int(np.trace(M @ M @ M))
    if name == "P4":
        return int(ones @ M @ M @ M @ ones)
    if name == "K1,3":
        d = M.sum(axis=1)
        return int(np.sum(d ** 3))
    if name == "C4":
        return int(np.trace(np.linalg.matrix_power(M, 4)))
    if name == "P5":
        return int(ones @ M @ M @ M @ M @ ones)
    if name == "C5":
        return int(np.trace(np.linalg.matrix_power(M, 5)))
    if name == "K1,4":
        d = M.sum(axis=1)
        return int(np.sum(d ** 4))
    raise ValueError(name)


def main():
    FS = ["K2", "P3", "K3", "P4", "K1,3", "C4", "P5", "C5", "K1,4"]
    dF = {"K2": 1, "P3": 2, "K3": 2, "P4": 3, "K1,3": 3, "C4": 3, "P5": 4, "C5": 4, "K1,4": 4}
    builders = {
        "C5": lambda: cycle(5), "C7": lambda: cycle(7),
        "C5sq": lambda: strong_product(cycle(5), cycle(5)),
        "C7sq": lambda: strong_product(cycle(7), cycle(7)),
        "C5xC7": lambda: strong_product(cycle(5), cycle(7)),
        "Petersen": petersen,
        "P3": lambda: path(3), "P4": lambda: path(4), "P5": lambda: path(5),
        "P6": lambda: path(6), "P7": lambda: path(7), "P8": lambda: path(8),
        "C4": lambda: cycle(4), "C6": lambda: cycle(6), "C8": lambda: cycle(8),
        "C9": lambda: cycle(9),
        "K2,2": lambda: complete_bipartite(2, 2), "K2,3": lambda: complete_bipartite(2, 3),
        "K2,4": lambda: complete_bipartite(2, 4), "K2,5": lambda: complete_bipartite(2, 5),
    }
    order = ["C5", "C7", "C5sq", "C7sq", "C5xC7", "Petersen", "P3", "P4", "P5", "P6", "P7",
             "P8", "C4", "C6", "C8", "C9", "K2,2", "K2,3", "K2,4", "K2,5"]
    rows = []
    ttab = {}
    for g in order:
        A = builders[g]()
        n = A.shape[0]
        al, st, ok = alpha_milp(A)
        tt = {}
        for F in FS:
            h = hom_counts(F, A)
            tt[F] = (h, n ** ({"K2": 2, "P3": 3, "K3": 3, "P4": 4, "K1,3": 4, "C4": 4, "P5": 5, "C5": 5, "K1,4": 5}[F]))
        ttab[g] = tt
        rows.append((g, al, st, ok, n, tt))
        print(g, "n", n, "alpha", al, "status", st, "witness_ok", ok,
              "t(K2)=", tt["K2"], flush=True)
    # LP: vars e_F (free). constraints: sum e_F log t(F,G) >= log alpha(G) for all G
    # equivalently -sum e log t <= -log alpha; plus -sum e d_F >= 1 -> sum e d_F <= -1.
    A_ub = []
    b_ub = []
    names = []
    for g, al, st, ok, n, tt in rows:
        A_ub.append([-math.log(tt[F][0] / tt[F][1]) for F in FS])
        b_ub.append(-math.log(al))
        names.append("valid:" + g)
    A_ub.append([dF[F] for F in FS])
    b_ub.append(-1.0)
    names.append("edgeless")
    c = [math.log(ttab["C7"][F][0] / ttab["C7"][F][1]) for F in FS]  # minimize log f(C7)
    res = linprog(c=c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(None, None)] * len(FS),
                  method="highs")
    print("\nLP status", res.status, res.message)
    print("obj log f(C7) =", res.fun, " f(C7)=", math.exp(res.fun), " theta=", THETA)
    print("e =", res.x)
    print("f(C7) < theta ?", math.exp(res.fun) < THETA)
    # margins at minimizer
    margins = {}
    for g, al, st, ok, n, tt in rows:
        logf = sum(res.x[i] * math.log(tt[F][0] / tt[F][1]) for i, F in enumerate(FS))
        margins[g] = {"f": math.exp(logf), "alpha": al, "margin": math.exp(logf) - al}
    ed = sum(res.x[i] * dF[F] for i, F in enumerate(FS))
    print("edgeless exponent -sum e d =", -ed, "(need >=1)")
    print("min validity margin:", min(v["margin"] for v in margins.values()))
    print("dual marginals (ineqlin.marginals):", None if res.ineqlin is None else list(np.round(res.ineqlin.marginals, 6)))
    out = {"theta": THETA, "F_list": FS, "graphs": order, "t_exact": ttab,
           "alpha": {g: al for g, al, st, ok, n, tt in rows},
           "lp_status": int(res.status), "lp_message": str(res.message),
           "lp_success": bool(res.success), "obj_log_f_C7": float(res.fun),
           "f_C7": math.exp(float(res.fun)), "e": [float(x) for x in res.x],
           "edgeless_exponent_minus_sum_ed": float(-ed),
           "validity_margins": margins,
           "dual_marginals": None if res.ineqlin is None else [float(x) for x in res.ineqlin.marginals],
           "names": names,
           "note": "independent re-implementation; if LP optimum is 3.5 > theta, every exponent vector in this F-list satisfying testbench validity has f(C7)>=3.5"}
    with open(os.path.join(OUT, "31_reflexive_lp_check.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
