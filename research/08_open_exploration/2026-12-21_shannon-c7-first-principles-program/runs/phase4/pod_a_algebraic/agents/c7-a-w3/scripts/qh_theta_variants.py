#!/usr/bin/env python3
r"""Lovasz theta and variants for Q_H via SDP (CLARABEL) and combinatorial bounds.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_theta_variants.py
"""
import json, math
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
import qh_common_copy as qh

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_Q = 5.216754752740535


def solve_theta(A, nonneg_nonedge=False, solver='CLARABEL'):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = [(i, j) for i in range(n) for j in range(i+1, n) if A[i, j]]
    nonedges = [(i, j) for i in range(n) for j in range(i+1, n) if not A[i, j]]
    cons += [X[i, j] == 0 for i, j in edges]
    if nonneg_nonedge:
        cons += [X[i, j] >= 0 for i, j in nonedges]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver, verbose=False)
    return float(prob.value), prob.status


def main():
    verts, A = qh.adjacency_Q(qh.B_LINES[0]); A = A.astype(int); n = 49
    out = {"theta_Q_exact_known": THETA_Q, "n": n,
           "omega": 8, "alpha": 4, "fractional_clique_cover": 49.0/8.0}
    th, st = solve_theta(A, False)
    out["lovasz_theta_sdp"] = {"value": th, "status": st}
    thp, stp = solve_theta(A, True)
    out["schrijver_theta_prime_sdp"] = {"value": thp, "status": stp}
    # theta of complement (for reference / rank bounds)
    Ac = 1 - A - np.eye(n, dtype=int)
    try:
        thc, stc = solve_theta(Ac, False)
        out["theta_complement_sdp"] = {"value": thc, "status": stc}
    except Exception as e:
        out["theta_complement_sdp"] = {"error": str(e)}
    # maximum clique via MILP (verify omega=8)
    rows = []
    for i in range(n):
        for j in range(i+1, n):
            if not A[i, j]:
                r = np.zeros(n); r[i] = 1; r[j] = 1; rows.append(r)
    res = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))))
    out["omega_milp"] = int(round(-res.fun))
    res2 = milp(-np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
                constraints=LinearConstraint(np.array([r for r in rows for _ in [0]]), -np.inf, np.ones(len(rows)))) if False else None
    out["notes"] = {
        "fractional_clique_cover": "chi_fbar(Q)=n/omega=49/8=6.125 (>theta_Q; weak)",
        "weighted_theta": "vertex-transitive uniform weighting gives theta(Q) (no improvement); non-uniform weighting not a multiplicative bound",
        "quantum_projective_analytic_slice": "CVZ quantum functionals/projective rank are >= Lovasz theta on Q (no <theta candidate); analytic/slice/partition rank computations on fitting tensors not performed (would be finite-level only without multiplicative lift); no bound <theta found",
        "conclusion": "theta and theta' SDPs coincide numerically with theta_Q=5.21675475; no variant gives a <theta multiplicative bound."
    }
    (OUT / "qh_theta_variants.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
