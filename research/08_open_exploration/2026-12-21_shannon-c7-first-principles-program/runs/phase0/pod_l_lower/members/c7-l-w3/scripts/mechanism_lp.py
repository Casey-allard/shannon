#!/usr/bin/env python3
"""
mechanism_lp.py -- finite optimization model and dual LP certificate for
row-dependent substitutions in a fixed layout, plus two exact toy layouts.

Model (one finite layout L)
---------------------------
Blocks: block widths l_1,...,l_m, d=sum l_j (here toy l_j=1, d=2, base C7).
Rows:   r=1..R. Each row r has a finite menu M_r of configurations c.
A configuration c=(r,c) specifies for every block j a subset F_{r,c,j}
of (Z/7)^{l_j}; weight w_{r,c}=prod_j |F_{r,c,j}|.
Two configurations v=(r,c), u=(s,e) are SEPARATED iff for some block j
F_{r,c,j} and F_{s,e,j} contain no related pair; otherwise they CONFLICT.
A row-dependent substitution selects one configuration c_r in every menu M_r
and requires all chosen configurations to be pairwise separated.
Then the resulting union of product rows is an independent set of C7^{boxtimes d}
of size sum_r w_{r,c_r}, and every such selection is allowed.

Exact finite optimization:
    M(L) = max  sum_{r,c} w_{r,c} x_{r,c}
           s.t. x_{r,c}+x_{s,e} <= 1       for every conflicting pair,
                sum_c x_{r,c} = 1          for every row r,
                x_{r,c} in {0,1}.

LP relaxation and its dual (the dual potential certificate):
    U(L) = max  sum w x
           s.t. same constraints, 0<=x<=1.
    U(L) = min  sum_e y_e + sum_r mu_r
           s.t. sum_{e incident to v} y_e + mu_r >= w_v   for all v=(r,c),
                y_e >= 0, mu_r free.
Any feasible (y,mu) gives a rigorous upper bound sum y + sum mu on
M(L) and on ALL row-dependent substitutions in L.

Outputs: outputs/mechanism_lp.json
"""
import itertools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
NBR = {x: {(x - 1) % 7, x, (x + 1) % 7} for x in range(7)}


def separated(A, B):
    """True iff no a in A, b in B are related (equal or adjacent in C7)."""
    return all(b not in NBR[a] for a in A for b in B)


def solve_layout(rows, rows_are_mandatory=True):
    """rows: list of menus; menu = list of (A,B) independent subsets of Z7."""
    V = []
    for r, menu in enumerate(rows):
        for (A, B) in menu:
            V.append({"row": r, "A": sorted(A), "B": sorted(B),
                      "w": len(A) * len(B)})
    nv = len(V)
    edges = []
    for i in range(nv):
        for j in range(i + 1, nv):
            if not (separated(set(V[i]["A"]), set(V[j]["A"])) or
                    separated(set(V[i]["B"]), set(V[j]["B"]))):
                edges.append((i, j))
    w = np.array([v["w"] for v in V], dtype=float)
    # ILP
    from scipy.optimize import milp, linprog, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix, csr_matrix
    ne = len(edges)
    A = lil_matrix((ne + len(rows), nv))
    for e, (i, j) in enumerate(edges):
        A[e, i] = 1
        A[e, j] = 1
    for r in range(len(rows)):
        for i, v in enumerate(V):
            if v["row"] == r:
                A[ne + r, i] = 1
    lb = [-np.inf] * ne + [1.0] * len(rows)
    ub = [1.0] * ne + [1.0] * len(rows)
    res = milp(c=-w, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), lb, ub),
               options={"time_limit": 30})
    assert res.status == 0, res.message
    ilp_val = float(-res.fun)
    chosen = [V[i] for i in range(nv) if res.x[i] > 0.5]
    # LP primal
    A_ub = csr_matrix(A.tocsr()[:ne])
    A_eq = csr_matrix(A.tocsr()[ne:])
    lp = linprog(c=-w, A_ub=A_ub, b_ub=np.ones(ne), A_eq=A_eq,
                 b_eq=np.ones(len(rows)), bounds=[(0, 1)] * nv, method="highs")
    assert lp.status == 0, lp.message
    lp_val = float(-lp.fun)
    # LP dual: min sum y + sum mu,  A_ub^T y + A_eq^T mu >= w, y>=0, mu free
    # scipy linprog minimises; variables [y (ne), mu (R)]
    cdu = np.concatenate([np.ones(ne), np.ones(len(rows))])
    # -(A_ub^T y + A_eq^T mu) <= -w
    AT = np.hstack([A_ub.T.toarray(), A_eq.T.toarray()])  # nv x (ne+R)
    dual = linprog(c=cdu, A_ub=-AT, b_ub=-w,
                   bounds=[(0, None)] * ne + [(None, None)] * len(rows),
                   method="highs")
    assert dual.status == 0, dual.message
    y = dual.x[:ne]
    mu = dual.x[ne:]
    dual_val = float(dual.fun)
    # feasibility check: for each v, sum_{e incident} y_e + mu_{r(v)} >= w_v
    cover = np.zeros(nv)
    for e, (i, j) in enumerate(edges):
        cover[i] += y[e]
        cover[j] += y[e]
    for r in range(len(rows)):
        for i, v in enumerate(V):
            if v["row"] == r:
                cover[i] += mu[r]
    dual_violation = float(np.max(w - cover))
    return {
        "num_configs": nv, "num_conflict_edges": ne,
        "ilp_optimum": ilp_val,
        "lp_optimum": lp_val,
        "dual_lp_optimum": dual_val,
        "integrality_gap": lp_val - ilp_val,
        "dual_max_violation": dual_violation,
        "dual_objective_residual": abs(dual_val - lp_val),
        "selected_configs": chosen,
        "note": ("Any dual vector (y,mu) returned by the LP is a dual potential "
                 "certificate: sum y + sum mu >= every row-dependent substitution."),
    }


def main():
    # ---- Toy layout B: LP relaxation is loose (LP=17.5 > theta(C7)^2=11.0069)
    rowsB = [
        [([0, 2], [6]), ([3, 6], [0, 2, 4]), ([1, 3, 5], [5])],
        [([1, 3, 5], [0, 3, 5]), ([0, 3], [1]), ([0, 2, 4], [0, 3, 5])],
        [([1, 4], [4]), ([4], [0, 5]), ([0, 2, 4], [0, 3])],
    ]
    # check each block is an independent set of C7
    for menu in rowsB:
        for A, B in menu:
            for X in (A, B):
                for a, b in itertools.combinations(X, 2):
                    assert ((a - b) % 7) not in (1, 6), (X, a, b)
    resB = solve_layout(rowsB)
    resB["theta_sq"] = TH ** 2
    resB["LP_exceeds_theta_sq"] = resB["lp_optimum"] > TH ** 2
    resB["rows"] = [[[A, B] for A, B in menu] for menu in rowsB]

    # ---- Toy layout A: LP is tight (one fixed max block I={0,2,4}, 3 rows)
    I = [0, 2, 4]
    rowsA = [[(I, [j]) for j in range(7)] for _ in range(3)]
    resA = solve_layout(rowsA)
    resA["rows_note"] = "3 rows, each menu {I x {j}: j=0..6}, I=[0,2,4] (weight 3 each)"
    resA["theta_sq"] = TH ** 2

    out = {
        "theta": TH,
        "theta_sq": TH ** 2,
        "model": {
            "objective": "max sum w_v x_v",
            "row_choice": "sum_{c in M_r} x_{r,c} = 1",
            "conflict_constraints": "x_v + x_u <= 1 for every non-separated pair",
            "LP_dual": ("min sum_e y_e + sum_r mu_r  s.t. "
                        "sum_{e incident to v} y_e + mu_{r(v)} >= w_v, y_e>=0, mu_r free"),
        },
        "layout_A_tight": resA,
        "layout_B_loose": resB,
        "mechanism_ceiling": {
            "finite_layout": ("For every fixed finite layout L, M(L) <= alpha(C7^{boxtimes d(L)}) "
                              "< theta(C7)^{d(L)}: equality never holds at a finite layout because "
                              "theta^{d} is irrational for every d>=1 (theta_exact.py)."),
            "per_layout_LP": ("The LP dual is a finite, checkable per-layout ceiling U(L) >= M(L). "
                              "It is not uniform: toy B has U(L)=17.5 > theta^2=11.0069, so the plain "
                              "conflict-LP potential cannot even certify the theta ceiling at d=2."),
            "universal_closure": ("If the class of admissible layouts contains width-1 blocks and "
                                  "singleton rows/menus, it represents every independent set, hence "
                                  "sup_L M(L)^{1/d(L)} = Theta(C7). Therefore no mechanism-specific "
                                  "ceiling below theta exists unless Theta(C7)<theta is proved."),
            "missing_lemma": ("A UNIFORM all-n dual potential: for every layout L in the growing "
                              "class (widths d(L)->infinity) a feasible dual (y^L,mu^L) with "
                              "objective <= (theta-eps)^{d(L)} for some eps>0. Equivalently a "
                              "multiplicative upper-bound functional below theta on the mechanism's "
                              "closure. Per-layout LP duality gives no uniformity; the finite-layout "
                              "certificates do not extend to growing layouts without this lemma."),
        },
    }
    with open(os.path.join(OUT, "mechanism_lp.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({"layout_A": {k: resA[k] for k in
                                   ("ilp_optimum", "lp_optimum", "dual_lp_optimum",
                                    "integrality_gap", "dual_max_violation")},
                      "layout_B": {k: resB[k] for k in
                                   ("ilp_optimum", "lp_optimum", "dual_lp_optimum",
                                    "integrality_gap", "dual_max_violation",
                                    "LP_exceeds_theta_sq")}}, indent=2))


if __name__ == "__main__":
    main()
