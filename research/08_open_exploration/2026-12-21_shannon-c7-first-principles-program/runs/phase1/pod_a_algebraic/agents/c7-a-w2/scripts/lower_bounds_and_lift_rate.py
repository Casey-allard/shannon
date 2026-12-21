#!/usr/bin/env python3
r"""Phase 1: block-simplex lift growth rate + lower-bound audit for r_+(C7^2k).

(1) Clique-cover numbers q_b = \bar{chi}(C7^b) = chi(overline{C7^b}) via set-cover MILP for b=1,2,3.
(2) Fractional lower bound q_b >= (7/2)^b, recurrence q_{b+1} >= ceil(7 q_b / 2), so
       rho := lim_b q_b^{1/b}  exists and  rho in [7/2, 14^{1/2}] (using q_2=14) or <=49^{1/3} if q_3=49.
(3) Block-simplex lift: Phi_Box(G box H) <= \bar{chi}(H) Phi_Box(G).  Hence
       limsup_n Phi_Box(C7^n)^{1/n} <= inf_b q_b^{1/b} = rho >= 7/2 > theta(C7).
    Also computes the explicit DP upper bounds U[n] from the lift using q_1=4,q_2=14 and base
    U[1]=3, U[2]<=11, U[3]<=42 (prior Stage18/Phase0 values).
(4) Lower bounds for r_+(C7^k): alpha-1 (proved, with the regular-polygon tightness check at C7).
"""
import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def cliques_C7_power(b):
    """All maximal cliques of C7^b: products of b edges (size 2^b), enumerated by base vertices."""
    verts = list(itertools.product(range(7), repeat=b))
    vidx = {v: i for i, v in enumerate(verts)}
    # edge {a,a+1} per coordinate; maximal clique indexed by base a (7 choices each coord)
    cliques = []
    for a in itertools.product(range(7), repeat=b):
        Q = []
        for eps in itertools.product((0, 1), repeat=b):
            Q.append(tuple((a[i] + eps[i]) % 7 for i in range(b)))
        cliques.append([vidx[v] for v in Q])
    return verts, cliques


def clique_cover_milp(b, time_limit=60.0):
    verts, cliques = cliques_C7_power(b)
    nv = len(verts)
    nc = len(cliques)
    # variable z_c in {0,1}; cover constraints sum_{c containing v} z_c >= 1; minimize sum z_c
    A = np.zeros((nv, nc))
    for ci, Q in enumerate(cliques):
        for v in Q:
            A[v, ci] = 1.0
    c = np.ones(nc)
    res = milp(c=c, integrality=np.ones(nc), bounds=Bounds(np.zeros(nc), np.ones(nc)),
               constraints=[LinearConstraint(A, np.ones(nv), np.full(nv, np.inf))],
               options={"time_limit": time_limit, "disp": False})
    return {
        "b": b,
        "status": int(res.status),
        "success": bool(res.success),
        "message": str(res.message)[:100],
        "cover_number": (int(round(float(res.fun))) if res.x is not None and res.success else None),
        "lower_bound_volume": int(math.ceil(7 ** b / 2 ** b)),
        "lower_bound_fractional": 7 ** b / 2 ** b,
        "lower_bound_recurrence": None,
        "n_vertices": nv,
        "n_max_cliques": nc,
    }


def main():
    out = {"theta_C7": THETA7, "theta_C7_sq": THETA7 ** 2, "theta_C7_pow3": THETA7 ** 3}
    # ---- clique cover numbers ----
    q = {}
    # b=1: exact edge cover of C7 = 4
    q[1] = 4
    out["q1"] = {"value": 4, "note": "minimum edge cover of C7 = ceil(7/2)=4; fractional (7/2)^1=3.5"}
    rows = {}
    for b in (2, 3):
        r = clique_cover_milp(b, time_limit=60.0)
        if b == 3:
            r["lower_bound_recurrence"] = int(math.ceil(7 * q[2] / 2.0)) if 2 in q else None
        rows[str(b)] = r
        if r["cover_number"] is not None:
            q[b] = r["cover_number"]
        print(f"b={b}: cover={r['cover_number']} status={r['status']}", file=sys.stderr, flush=True)
    out["clique_cover_milp"] = rows
    out["q_values"] = q
    # theoretical ceilings of recurrence lower bound from q1=4
    rec = {str(b): int(math.ceil(4 * (3.5 ** (b - 1)))) for b in range(1, 8)}
    out["recurrence_lower_bounds_q_b"] = rec

    # ---- rate bounds on rho = lim q_b^{1/b} ----
    upper = None
    if 2 in q:
        upper = q[2] ** 0.5
    if 3 in q:
        upper = min(upper, q[3] ** (1.0 / 3.0)) if upper is not None else q[3] ** (1.0 / 3.0)
    out["rho_lower"] = 3.5
    out["rho_upper_using_known_q"] = upper
    out["rho_upper_sqrt14"] = 14 ** 0.5
    out["rho_above_theta"] = bool(3.5 > THETA7)

    # ---- lift upper bounds DP ----
    # U[n] = upper bound on Phi_Box(C7^n)=1+r_+(C7^n), from block-simplex lift:
    # Phi_Box(C7^{a+b}) <= q_b * Phi_Box(C7^a)  (G=C7^a, H=C7^b).
    # Base values: U[1]=3 (r_+(C7)=2), U[2]=11 (Stage18 rank-10 witness), U[3]<=42 (Stage18 V41).
    U = {0: 1, 1: 3, 2: 11, 3: 42}
    for n in range(4, 13):
        best = float("inf")
        best_split = None
        for a in range(0, n):
            b = n - a
            if b in q and a in U:
                val = U[a] * q[b]
                if val < best:
                    best = val
                    best_split = (a, b)
        U[n] = best
        out.setdefault("lift_upper_bounds", {})[str(n)] = {
            "U_n": best, "split_a_b": best_split, "root": best ** (1.0 / n) if best < float("inf") else None
        }
    out["lift_base_U"] = {str(k): v for k, v in U.items() if k <= 3}
    out["lift_upper_bounds_roots"] = {
        str(n): (U[n] ** (1.0 / n) if U[n] < float("inf") else None)
        for n in range(1, 13)
    }
    # r_+ upper bounds = U[n]-1
    out["lift_r_plus_upper"] = {str(n): (U[n] - 1 if U[n] < float("inf") else None) for n in range(1, 13)}

    # ---- lower-bound audit ----
    out["alpha_anchors"] = {"C7": 3, "C7^2": 10, "C7^3": 33, "C7^4": 108}
    out["r_plus_lower_alpha_minus_1"] = {"C7^2": 9, "C7^3": 32, "C7^4": 107}
    # regular 7-gon tightness: r_+(C7)=2=alpha-1
    vec = np.array([[math.cos(2 * math.pi * k / 7), math.sin(2 * math.pi * k / 7)] for k in range(7)])
    G = vec @ vec.T
    nonedge_vals = [G[i][j] for i in range(7) for j in range(7) if i != j and (i - j) % 7 not in (1, 6)]
    out["regular_heptagon_check"] = {
        "rank": 2, "max_nonedge_dot": float(max(nonedge_vals)),
        "min_edge_dot": float(min(G[i][j] for i in range(7) for j in range(7) if i != j and (i - j) % 7 in (1, 6))),
        "alpha_C7_minus_1": 2}
    # inequality audit: candidate lower bounds (all fail/are weaker than alpha-1 on C7^4)
    out["candidate_lower_bounds_audit"] = {
        "alpha-1": {"C7^4": 107, "tight_example": "C7: r_+=2=alpha-1"},
        "n/chi(G) - 1 (product coloring chi<=3^n)": {"C7^4": 7 ** 4 / 3 ** 4 - 1},
        "n/chi_f(G) - 1 (chi_f(C7)<=7/3)": {"C7^4": 7 ** 4 / (7 / 3.0) ** 4 - 1},
        "omega_f(complement)-1 (invalid: contradicted by C7^2 r_+<=10 < 12.25)": {"value": 12.25 - 1},
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
