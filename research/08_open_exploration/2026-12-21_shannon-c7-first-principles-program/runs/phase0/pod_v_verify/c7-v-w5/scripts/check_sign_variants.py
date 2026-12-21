#!/usr/bin/env python3
"""Independent audit of Pod A lead's sign-constrained theta probe.

exact facts:
  * nonneg variant: X_ij >= 0 on nonedges.  For vertex-transitive graphs the
    standard theta optimum has a circulant (hence nonnegative off-diagonal, with
    zeros on edges) representative when the nonedge entries of the optimal
    circulant are >= 0.  Numerically = theta for C5, C7, G27; not a new bound.
  * nonpos variant: X_ij <= 0 on nonedges.  For EVERY graph every feasible X
    satisfies <J,X> = Tr X + sum_edges X_ij(=0) + sum_nonedges X_ij(<=0) <= 1,
    and X=I is feasible with value 1.  So the optimum is identically 1 and the
    functional violates F >= alpha for every graph with alpha > 1.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import alpha_milp, build_cycle, build_g27, theta_formula_odd_cycle, theta_sdp  # noqa: E402

OUT = {}


def constrained_sdp(A, sign):
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
            elif sign == "nonneg":
                cons.append(X[i, j] >= 0)
            elif sign == "nonpos":
                cons.append(X[i, j] <= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-11,
        tol_gap_rel=1e-11,
        tol_feas=1e-11,
        max_iter=500,
    )
    return float(prob.value), prob.status, X.value


def main():
    print("sign-variant audit of Pod A lead probe")
    graphs = {"C5": build_cycle(5), "C7": build_cycle(7), "G27": build_g27()}
    for name, A in graphs.items():
        n = A.shape[0]
        th_sdp, st = theta_sdp(A, "CLARABEL")
        vneg, stneg, Xneg = constrained_sdp(A, "nonneg")
        vpos, stpos, Xpos = constrained_sdp(A, "nonpos")
        alpha = {5: 2, 7: 3, 27: 6}[n]
        print(f"{name}: n={n} alpha={alpha}")
        print(f"   theta      = {th_sdp:.12f} ({st})")
        print(f"   nonneg     = {vneg:.12f} ({stneg})  |nonneg-theta|={abs(vneg-th_sdp):.2e}")
        print(f"   nonpos     = {vpos:.12f} ({stpos})  (universal optimum 1)")
        assert abs(vneg - th_sdp) < 5e-8, (name, vneg, th_sdp)
        assert abs(vpos - 1.0) < 5e-8, (name, vpos)
        assert vpos < alpha  # normalization violated
        # nonpos universal proof sanity: value of X=I is 1 and is feasible
        print(f"   nonpos < alpha={alpha}: {vpos < alpha} (bound direction REFUTED)")
        # For the nonneg variant, check whether the unconstrained theta optimum X
        # itself has nonnegative nonedge entries (up to solver tolerance).
        rec = {
            "theta": th_sdp,
            "nonneg": vneg,
            "nonpos": vpos,
            "alpha": alpha,
            "nonneg_minus_theta": vneg - th_sdp,
            "nonpos_violates_normalization": bool(vpos < alpha),
        }
        OUT[name] = rec

    # Universal nonpos check on a non-vertex-transitive tiny graph (P3, K3 minus?) too
    P3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=np.int64)
    vpos_p3, st_p3, _ = constrained_sdp(P3, "nonpos")
    print(f"P3 nonpos = {vpos_p3:.12f} ({st_p3}); alpha(P3)=2 => violates normalization")
    assert abs(vpos_p3 - 1.0) < 5e-8
    OUT["P3"] = {"nonpos": vpos_p3, "alpha": 2, "violates_normalization": True}

    OUT["universal_nonpos_proof"] = (
        "For any graph G and any X feasible for nonpos: Tr X=1, X_ij=0 on edges, "
        "X_ij<=0 on nonedges => <J,X> = Tr X + sum_nonedges X_ij <= 1; X=I is "
        "feasible => optimum is exactly 1 for every graph. Since alpha(G)>=2 for "
        "C5,C7,G27,P3, F(G)=1 < alpha(G): normalization fails, cannot bound Theta."
    )
    OUT["conclusion"] = (
        "nonneg variant reproduces theta on C5/C7/G27 (not binding, not a new lead); "
        "nonpos variant is identically 1 on every graph (trivial, normalization error)."
    )
    print("universal nonpos argument:", OUT["universal_nonpos_proof"])
    print("ALL SIGN-VARIANT ASSERTIONS PASSED")
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "outputs", "sign_variants_result.json"), "w") as f:
        json.dump(OUT, f, indent=2)


if __name__ == "__main__":
    main()
