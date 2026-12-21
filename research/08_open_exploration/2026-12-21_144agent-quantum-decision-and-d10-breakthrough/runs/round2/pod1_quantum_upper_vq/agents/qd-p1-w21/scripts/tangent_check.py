#!/usr/bin/env python3
"""First-order (tangent cone) ascent test at an exact T=3 strip-local point.

At a feasible X0 we linearise all constraints and solve an SDP for the best
first-order trace increase sum_p Tr Y_p.  If the optimum is > 0, a
counterexample branch may emanate; if it is 0 / infeasible, X0 is a
first-order local maximiser.
"""
import json, sys, warnings
warnings.simplefilter("ignore")
from pathlib import Path
import numpy as np
import cvxpy as cp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from psd_lib import conf_pairs

OUT = Path(__file__).resolve().parent.parent / "outputs"
PRIOR_NPZ = (Path(__file__).resolve().parents[6].parent
             / "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2"
             / "pod4_upper_round2/agents/lq-p4u-w08/outputs/strip_matrices_d4_from_round1.npz")


def base_classical(d, m=11):
    X = np.zeros((m, 7, d, d))
    for i, b in enumerate((0, 2, 4)):
        X[i, b] = np.eye(d)
    return X


def base_proj_d4():
    z = np.load(PRIOR_NPZ)
    P = np.stack([z[f"P_d4_b{b}"] for b in range(7)])
    m = 11
    X = np.zeros((m, 7, 4, 4))
    for b in range(7):
        S = 0.5 * (P[b] + P[b].T)
        w, Q = np.linalg.eigh(S)
        w = np.where(w > 0.5, 1.0, 0.0)
        X[b, b] = (Q * w) @ Q.T
    return X


def tangent_sdp(X0, verbose=False):
    m, nb, d, _ = X0.shape
    Y = [[cp.Variable((d, d), symmetric=True) for b in range(nb)] for i in range(m)]
    cons = []
    for i in range(m):
        for b in range(nb):
            X = 0.5 * (X0[i, b] + X0[i, b].T)
            w, Q = np.linalg.eigh(X)
            tol = 1e-7
            S = w > tol
            K = ~S
            if not S.any():
                cons.append(Y[i][b] >> 0)
            elif K.any():
                QK = Q[:, K]
                cons.append(QK.T @ Y[i][b] @ QK >> 0)
            # else full rank: Y free
    # sum <= I tangential constraints
    for i in range(m):
        A = X0[i].sum(axis=0)
        A = 0.5 * (A + A.T)
        w, Q = np.linalg.eigh(A)
        E1 = w > 1.0 - 1e-7
        if E1.any():
            Q1 = Q[:, E1]
            S = sum(Y[i][b] for b in range(nb))
            cons.append(Q1.T @ S @ Q1 << 0)
    # orthogonality linearised
    nbr = conf_pairs(m, nb)
    for p in range(m * nb):
        i, b = divmod(p, nb)
        for q in nbr[p]:
            if q <= p:
                continue
            j, bp = divmod(q, nb)
            Xp = 0.5 * (X0[i, b] + X0[i, b].T)
            Xq = 0.5 * (X0[j, bp] + X0[j, bp].T)
            if np.linalg.norm(Xp @ Xq) > 1e-7:
                raise ValueError("base not orthogonal")
            cons.append(cp.trace(Y[i][b] @ Xq + Xp @ Y[j][bp]) == 0)
    obj = cp.Maximize(sum(cp.trace(Y[i][b]) for i in range(m) for b in range(nb)))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, verbose=verbose)
    return {"status": prob.status, "value": None if prob.value is None else float(prob.value)}


if __name__ == "__main__":
    out = {}
    for d in (2, 3, 4):
        out[f"classical_d{d}"] = tangent_sdp(base_classical(d))
        print("classical", d, out[f"classical_d{d}"], flush=True)
    out["proj_d4"] = tangent_sdp(base_proj_d4())
    print("proj_d4", out["proj_d4"], flush=True)
    with open(OUT / "tangent_check.json", "w") as f:
        json.dump(out, f, indent=2)
