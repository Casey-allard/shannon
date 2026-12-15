#!/usr/bin/env python3
"""Track M1 — second solver/formulation cross-check: Lovasz DUAL SDP  min t s.t. tI - J + sum_e y_e (E_ij+E_ji) >= 0
solved by SCS through cvxpy (an operator-splitting conic solver with its own scaling/acceleration; no code shared
with m_theta_admm.py).  Bounds re-derived in plain numpy:
  UB = lambda_max(J - Y)  (Y = sym. matrix of y)   — valid for ANY y;
  LB from the PSD-constraint dual X: zero edge entries, shift by -lambda_min (+ 100 n eps ||X||), normalise.
CLI: python m1_scs_dual.py <out.json> <eps> <max_iters> <verts...>"""
import json, sys, time, warnings
import cvxpy as cp
import numpy as np
import scipy.sparse as sps
import scipy.sparse.csgraph as csg


def comp_theta(A, eps, iters):
    n = A.shape[0]
    E = np.argwhere(np.triu(A, 1)); m = len(E)
    t = cp.Variable(); y = cp.Variable(m)
    f1 = E[:, 0] * n + E[:, 1]; f2 = E[:, 1] * n + E[:, 0]
    Amap = sps.csc_matrix((np.ones(2 * m), (np.concatenate([f1, f2]), np.concatenate([np.arange(m)] * 2))), shape=(n * n, m))
    Y = cp.reshape(Amap @ y, (n, n), order="C")
    con = t * np.eye(n) - np.ones((n, n)) + Y >> 0
    prob = cp.Problem(cp.Minimize(t), [con])
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.SCS, eps_abs=eps, eps_rel=eps, max_iters=iters, verbose=False)
    Yn = (Amap @ y.value).reshape(n, n)
    lam = float(np.linalg.eigvalsh(np.ones((n, n)) - Yn)[-1])
    ub = lam + 100 * n * 2.23e-16 * (abs(lam) + 2 * float(np.abs(y.value).max()))
    X = np.asarray(con.dual_value, dtype=np.float64); X = 0.5 * (X + X.T)
    X[E[:, 0], E[:, 1]] = 0; X[E[:, 1], E[:, 0]] = 0
    ev = np.linalg.eigvalsh(X)
    sh = max(0.0, -float(ev[0])) + 100 * n * 2.23e-16 * float(np.abs(ev).max())
    lb = (float(X.sum()) + n * sh) / (float(np.trace(X)) + n * sh)
    return {"n": n, "status": prob.status, "scs_t": float(t.value), "lb": lb, "ub": ub, "secs": time.time() - t0}


out, eps, iters = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
res = {}
for path in sys.argv[4:]:
    P = np.loadtxt(path, dtype=np.int64)
    D = np.abs(P[:, None, :] - P[None, :, :]); D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2); np.fill_diagonal(A, False)
    nc, lab = csg.connected_components(sps.csr_matrix(A), directed=False)
    lb = ub = 0.0; comps = []
    for c in range(nc):
        idx = np.where(lab == c)[0]
        if len(idx) == 1:
            lb += 1; ub += 1; continue
        r = comp_theta(A[np.ix_(idx, idx)], eps, iters); comps.append(r); lb += r["lb"]; ub += r["ub"]
    res[path] = {"theta_lb": lb, "theta_ub": ub, "components": comps}
    print(json.dumps({path: res[path]}), flush=True)
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
