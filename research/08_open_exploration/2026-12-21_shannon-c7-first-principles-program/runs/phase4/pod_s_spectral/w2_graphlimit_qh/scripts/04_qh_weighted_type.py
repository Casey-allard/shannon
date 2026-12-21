#!/usr/bin/env python3
"""Hypothesis (b): weighted-type / Vrana refinements on Q.

For a spectral point f, F(Q,P)=log f(Q,P) is concave in P and invariant under Aut(Q).
Q is vertex-transitive, hence F(Q,P)<=F(Q,U) for every P, with equality at the uniform U:
a type-adaptive refinement cannot exceed the uniform value on Q.  In particular
theta(Q,P)<=theta(Q,U)=theta(Q).

We verify numerically by solving Marton's weighted-theta SDP:
  log theta(Q,P) = min_{(u,c) orthonormal rep of Qbar} - sum_i P_i log <u_i,c>^2,
equivalently max 2 sum_i P_i log g_i  s.t.  [[X,g],[g^T,1]]>=0, X_ii=1, X_ij=0 on
non-edges of Q (edges of Qbar), value = exp(-max).
Also records the Q adjacency spectrum (rank-11 translation scheme) and Hoffman bound.

Outputs: outputs/04_qh_weighted_type.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qh_lib

OUT = HERE.parent / "outputs"
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_Q = THETA_C7**3 / 7


def weighted_theta(A, P, solver="SCS", iters=50000):
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=int)  # non-edges of Q = edges of Qbar
    X = cp.Variable((n, n), symmetric=True)
    g = cp.Variable(n, nonneg=True)
    M = cp.bmat([[X, g[:, None]], [g[None, :], np.ones((1, 1))]])
    cons = [M >> 0, cp.diag(X) == 1]
    for i, j in np.argwhere(np.triu(C, 1) > 0):
        cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(2 * cp.sum(cp.multiply(P, cp.log(g)))), cons)
    try:
        val = prob.solve(solver=solver, max_iters=iters)
        if val is None:
            return {"value": None, "status": str(prob.status)}
        return {"value": float(math.exp(-val)), "status": str(prob.status), "solver": solver}
    except Exception as e:
        return {"value": None, "status": "error: " + str(e)}


def main():
    A, S, _ = qh_lib.build_Q()
    n = 49
    res = {"theta_Q": THETA_Q, "uniform": {}, "nonuniform": {}}
    U = np.ones(n) / n
    res["uniform"] = weighted_theta(A, U)
    print("uniform weighted theta", res["uniform"], flush=True)

    rng = np.random.default_rng(20261223)
    # spike: half mass on one vertex, rest uniform
    P_spike = np.full(n, 0.5 / (n - 1))
    P_spike[0] = 0.5
    P_rand = rng.dirichlet(np.ones(n))
    # a structured nonuniform type: two-level on first 7 vertices (a translation line)
    P_line = np.ones(n)
    P_line[:7] = 3.0
    P_line /= P_line.sum()
    for name, P in [("spike_50", P_spike), ("dirichlet_random", P_rand), ("line_weighted", P_line)]:
        r = weighted_theta(A, P)
        res["nonuniform"][name] = {"P": P.tolist(), **r}
        print(name, r, flush=True)

    # spectrum / rank-11 scheme information
    ev = np.linalg.eigvalsh(A.astype(float))
    vals, counts = np.unique(np.round(ev, 8), return_counts=True)
    res["spectrum"] = {"eigenvalues": vals.tolist(), "multiplicities": counts.tolist()}
    res["rank_translation_scheme"] = len(vals)
    res["hoffman_bound"] = float(49 * (-ev.min()) / (26 - ev.min()))
    res["theta_Q_Delsarte_recorded"] = "Delsarte LP = theta' = theta on Q and all powers (Phase 2/3 record)"
    res["concavity_symmetry_theorem"] = (
        "For any spectral point f and vertex-transitive Q, P->F(Q,P) is concave and Aut(Q)-invariant, "
        "hence F(Q,P)<=F(Q,U) for all P and f(Q)=F(Q,U). Thus type-adaptive/Vrana refinements cannot "
        "give a value above the uniform evaluation; theta(Q,P)<=theta(Q,U)=theta(Q)."
    )
    (OUT / "04_qh_weighted_type.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/04_qh_weighted_type.json")


if __name__ == "__main__":
    main()
