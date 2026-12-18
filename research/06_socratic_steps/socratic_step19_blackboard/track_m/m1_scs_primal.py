#!/usr/bin/env python3
"""Track M1 — second, independent formulation/solver for theta: cvxpy PRIMAL SDP
   max sum(X)  s.t.  X >= 0 (PSD), tr X = 1, X_ij = 0 (ij in E)
solved by SCS (high accuracy).  Certified bounds are re-derived from SCS output with plain numpy:
  UB = min over sign s of lambda_max(J + s*Z), Z = sym. matrix of the edge-constraint duals (any Z is a valid
       Lovasz dual certificate, so the sign convention of cvxpy duals does not matter);
  LB = (sum Xm + n*sh)/(tr Xm + n*sh), Xm = SCS X with edge entries zeroed, sh = max(0, -lambda_min(Xm)) + margin.
Per connected component (isolated vertices add 1).
CLI: python m1_scs_primal.py <out.json> <eps> <max_iters> <verts1> ...
"""
import json
import sys
import time
import warnings

import cvxpy as cp
import numpy as np
import scipy.sparse as sps
import scipy.sparse.csgraph as csg


def edges_of(P):
    D = np.abs(P[:, None, :] - P[None, :, :])
    D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2)
    np.fill_diagonal(A, False)
    return A


def solve_comp(A, eps, iters):
    n = A.shape[0]
    E = np.argwhere(np.triu(A, 1))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1, X[E[:, 0], E[:, 1]] == 0]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    with warnings.catch_warnings():  # 'inaccurate' status is fine: bounds are re-certified below
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps_abs=eps, eps_rel=eps, max_iters=iters, verbose=False)
    secs = time.time() - t0
    z = np.asarray(cons[2].dual_value, dtype=np.float64).ravel()
    ubs = []
    for sgn in (1.0, -1.0):
        M = np.ones((n, n))
        M[E[:, 0], E[:, 1]] += sgn * z
        M[E[:, 1], E[:, 0]] += sgn * z
        lam = float(np.linalg.eigvalsh(M)[-1])
        ubs.append(lam + 100 * n * 2.23e-16 * (abs(lam) + 2 * np.abs(z).max()))
    Xv = np.asarray(X.value, dtype=np.float64)
    Xv = 0.5 * (Xv + Xv.T)
    Xv[E[:, 0], E[:, 1]] = 0.0
    Xv[E[:, 1], E[:, 0]] = 0.0
    ev = np.linalg.eigvalsh(Xv)
    sh = max(0.0, -float(ev[0])) + 100 * n * 2.23e-16 * float(np.abs(ev).max())
    lb = (float(Xv.sum()) + n * sh) / (float(np.trace(Xv)) + n * sh)
    return {"n": n, "status": prob.status, "scs_value": float(prob.value), "lb": lb, "ub": min(ubs), "secs": secs}


def main():
    out, eps, iters = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    res = {}
    for path in sys.argv[4:]:
        P = np.loadtxt(path, dtype=np.int64)
        A = edges_of(P)
        nc, lab = csg.connected_components(sps.csr_matrix(A), directed=False)
        lb = ub = 0.0
        comps = []
        for c in range(nc):
            idx = np.where(lab == c)[0]
            if len(idx) == 1:
                lb += 1.0
                ub += 1.0
                continue
            r = solve_comp(A[np.ix_(idx, idx)], eps, iters)
            lb += r["lb"]
            ub += r["ub"]
            comps.append(r)
        res[path] = {"theta_lb": lb, "theta_ub": ub, "components": comps}
        print(json.dumps({path: {"lb": lb, "ub": ub, "comps": comps}}), flush=True)
        with open(out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
