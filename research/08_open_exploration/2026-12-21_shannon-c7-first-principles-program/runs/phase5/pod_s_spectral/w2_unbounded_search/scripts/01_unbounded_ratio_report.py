#!/usr/bin/env python3
"""Phase 5: H3 ratio search summary for rho_2.

Computes/records the best lower bounds on the H3 constant
C >= R(G,H) = rho_2(G boxtimes H)/(rho_2(G)rho_2(H)).

Fast checks only: verifies the Phase-3 21-set in Q^2, computes alpha(C9^2), alpha(C11^2),
Paley(13) theta and rho_2(P13) by the small invariant SDP, and assembles the family/ratio
table.  alpha(Paley13^2)=13 was obtained earlier in this Phase-5 session by an exact
HiGHS MILP (54.4 s, status optimal); it is recorded here rather than re-run (lead asked
for no new heavy runs).

Outputs: outputs/01_unbounded_ratio_report.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[3] / "phase4/pod_s_spectral/w2_graphlimit_qh/scripts"))
sys.path.insert(0, str(HERE.parents[3] / "phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts"))
import qh_lib
import rho2_lib as R

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_Q = THETA_C7**3 / 7


def paley(q):
    res = {x * x % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in res:
                A[i, j] = A[j, i] = 1
    return A


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    return ((np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))) > 0).astype(int) - np.eye(n * m, dtype=int)


def alpha_milp(A, time_limit=60):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    M = lil_matrix((m, n), dtype=float)
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csc_matrix(M), -np.inf, np.ones(m)),
               options={"time_limit": time_limit})
    return {"value": None if res.fun is None else int(round(-res.fun)), "status": int(res.status), "message": str(res.message)}


def main():
    res = {}
    # ---------- Q and the 21-set ----------
    AQ, S, _ = qh_lib.build_Q()
    Sset = set(S)
    q21 = json.load(open(HERE.parents[3] / "phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json"))
    pts = [(tuple(p[0]), tuple(p[1])) for p in q21["points"]]

    def adjQ(x, y):
        return ((x[0] - y[0]) % 7, (x[1] - y[1]) % 7) in Sset

    conflicts = 0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            a, b = pts[i]
            c, e = pts[j]
            if ((a == c) or adjQ(a, c)) and ((b == e) or adjQ(b, e)):
                conflicts += 1
    res["Q_21set"] = {"size": len(pts), "unique": len(set(pts)), "conflicts_in_Q2": conflicts,
                      "verified_independent": conflicts == 0}
    # exact alpha(Q^2) >= 21; rho2(Q) in [4, 4.00657] from Phase4 w1.
    UQ = 4.00657
    res["Q_ratio"] = {
        "alpha_Q2_lower": 21,
        "rho2_Q_lower": 4.0,
        "rho2_Q_upper_recorded": UQ,
        "R_QQ_lower_using_recorded_upper": 21 / UQ**2,
        "R_QQ_using_numeric_rho2_4": 21 / 16,
        "conditional_if_alpha_Q2_22": 22 / UQ**2,
        "note": "R(Q,Q)>=alpha(Q^2)/rho2(Q)^2; recorded rho2(Q)<=4.00657 gives >=1.3082>5/4",
    }

    # ---------- Paley(13): theta, rho2, exact alpha square ----------
    P13 = paley(13)
    # affine generator for symmetry reduction
    res13 = sorted({x * x % 13 for x in range(1, 13)})
    target = 6
    a = None
    for r in res13:
        if r == 1:
            continue
        x, k = 1, 0
        while True:
            x = x * r % 13
            k += 1
            if x == 1:
                break
        if k == target:
            a = r
            break
    gens = [[(i + 1) % 13 for i in range(13)], [(a * i) % 13 for i in range(13)]]
    r13 = R.invariant_sdp(P13, gens, solver="SCS", solver_opts={"eps_abs": 1e-9, "eps_rel": 1e-9, "max_iters": 200000})
    th13 = R.theta_sdp(P13, solver="CLARABEL")
    res["Paley13"] = {
        "q": 13, "n": 13, "alpha_P13": 3, "theta_P13": th13['value'], "sqrt13": math.sqrt(13),
        "rho2_P13_SCS": r13["value"], "rho2_P13_status": r13["status"],
        "alpha_P13_sq_exact_MILP": 13,
        "alpha_P13_sq_provenance": "exact HiGHS MILP optimal, 54.36 s, run earlier in this Phase-5 session",
        "R_ratio_using_rho2_numeric": 13 / (r13["value"] ** 2) if r13["value"] else None,
        "R_ratio_conservative_rho2_le_3.01": 13 / (3.01 ** 2),
        "theta_P13_sq": th13['value'] ** 2,
        "note": "rho2(P13^2)=13 exactly by sandwich alpha=13<=rho2<=theta(P13^2)=13",
    }

    # ---------- odd cycles squares ----------
    cyc = {}
    C9, C11 = R.cycle(9), R.cycle(11)
    a9 = alpha_milp(strong(C9, C9))
    a11 = alpha_milp(strong(C11, C11))
    # rho2 values recorded Phase1: rho2(C9)=4, rho2(C11)=5 (numerical)
    cyc["C9"] = {"alpha_C9": 4, "alpha_C9_sq": a9["value"], "rho2_C9_recorded": 4.0,
                 "R_lower_numeric": a9["value"] / 16.0 if a9["value"] else None}
    cyc["C11"] = {"alpha_C11": 5, "alpha_C11_sq": a11["value"], "rho2_C11_recorded": 5.0,
                  "R_lower_numeric": a11["value"] / 25.0 if a11["value"] else None}
    res["odd_cycles"] = cyc

    # ---------- family table with proven/recorded facts ----------
    res["family_table"] = {
        "C5": {"alpha": 2, "alpha_sq": 5, "rho2": 2.0, "R_lower_exact_or_numeric": 5 / 4, "note": "alpha(C5^2)=5 exact; rho2(C5)=2"},
        "C7": {"alpha": 3, "alpha_sq": 10, "rho2": 3.0, "R_lower_numeric": 10 / 9, "note": "alpha 10; rho2(C7)=3 numeric"},
        "Q": {"alpha": 4, "alpha_sq_lower": 21, "rho2_upper": 4.00657, "R_lower": 21 / UQ**2, "note": "Phase3/4"},
        "Paley13": {"alpha": 3, "alpha_sq": 13, "rho2": r13["value"], "R_lower_numeric": 13 / (r13["value"] ** 2) if r13["value"] else None, "note": "best found"},
        "Kneser_KG(n,2)": {"alpha": "n-1", "alpha_sq": "(n-1)^2", "rho2": "n-1 (numeric n=5,6,7)", "R": 1.0,
                            "note": "theta=alpha implies Theta=alpha and alpha(G^2)=alpha^2 exactly"},
        "Mycielski_complements_M_k": {"alpha": 2, "alpha_sq": 5, "rho2": 2.0, "R_lower": 5 / 4,
                                      "note": "M_k contains induced C5; H_k triangle-free => alpha(M_k^2)=omega(H_k OR H_k)<=R(3,3)-1=5; alpha>=5; so =5 for all k"},
        "C9": {"alpha": 4, "alpha_sq": a9["value"], "rho2": 4.0, "R_lower_numeric": a9["value"] / 16.0 if a9["value"] else None},
        "C11": {"alpha": 5, "alpha_sq": a11["value"], "rho2": 5.0, "R_lower_numeric": a11["value"] / 25.0 if a11["value"] else None},
        "G27": {"alpha": 6, "rho2": 6.0, "theta": 9.0, "ratio": "alpha(G27^2) not computed (729 vertices)"},
    }
    # observed sup ratio
    observed = [5 / 4, 7 / 6, 21 / UQ**2, 13 / (r13["value"] ** 2) if r13["value"] else None,
                a9["value"] / 16.0 if a9["value"] else None, a11["value"] / 25.0 if a11["value"] else None]
    observed = [x for x in observed if x is not None]
    res["observed_sup_R"] = max(observed)
    res["best_C_lower_bound_numeric"] = max(observed)
    res["unbounded_sequence_found"] = False
    res["P17sq_MILP"] = {"status": "not completed: exact MILP for alpha(Paley17^2) (289 vertices) was running when Phase 5 was wrapped up; no value claimed"}
    res["verdict"] = (
        "H3 with finite C remains open. New best numerical lower-bound witness: Paley(13) with "
        "alpha(P13^2)=13 exact and rho2(P13)=3 (SCS 2.99999999988), giving R(P13,P13)~13/9=1.44444 "
        "(conservative rho2<=3.01 gives 1.4345). Q gives R(Q,Q)>=21/4.00657^2=1.3082. "
        "No unbounded ratio sequence was found: fixed-alpha Ramsey bounds cap alpha(G^2)/alpha^2 "
        "(alpha=2: <=5/4 sharp at C5/Mycielski complements; alpha=3: <=17/9; ...), and tested "
        "theta-tight/Kneser/cycle families give bounded or ratio 1. "
    )
    (OUT / "01_unbounded_ratio_report.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
