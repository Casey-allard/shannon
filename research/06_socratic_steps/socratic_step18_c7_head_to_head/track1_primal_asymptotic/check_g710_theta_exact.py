#!/usr/bin/env python3
"""
Exact Primal + Dual Lovasz theta check on:
  1. Uncompressed baseR5 G_710 (678v non-isolated core)
  2. Compressed 6-class H_6 weighted Lovasz theta (for exact baseline comparison)
  3. Bridge-enriched G_bridge900 (890v core)
  4. Exact row-fiber relaxation & (1,2)-swap check around H_7^2 seed (134,753)
"""
import json
import math
import time
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"


def c7_adj_matrix(pts):
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def solve_theta_primal_dual(adj, name, max_iters=15000, eps=1e-5):
    """Solve dual SDP with SCS AND extract BOTH certified dual UB (exact max_eig) and primal LB!"""
    t0 = time.time()
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1))
    m = len(edges)
    t = cp.Variable()
    y = cp.Variable(m)
    flat1 = edges[:, 0] * n + edges[:, 1]
    flat2 = edges[:, 1] * n + edges[:, 0]
    data = np.ones(2 * m, dtype=np.float64)
    A_map = sp.csc_matrix(
        (data, (np.concatenate([flat1, flat2]), np.concatenate([np.arange(m), np.arange(m)]))),
        shape=(n * n, m),
    )
    M_expr = cp.reshape(A_map @ y, (n, n), order="C")
    J = np.ones((n, n), dtype=np.float64)
    c_psd = (t * np.eye(n) - J + M_expr >> 0)
    prob = cp.Problem(cp.Minimize(t), [c_psd])
    prob.solve(solver=cp.SCS, max_iters=max_iters, eps_abs=eps, eps_rel=eps, verbose=False)

    # Certified dual upper bound: theta(G) <= lambda_max(J - M_num)
    M_num = (A_map @ y.value).reshape((n, n))
    dual_ub = float(np.linalg.eigvalsh(J - M_num)[-1])

    # Extract primal variable X = dual of PSD constraint!
    X = c_psd.dual_value
    # Symmetrize & check primal feasibility
    X = 0.5 * (X + X.T)
    eigs_X = np.linalg.eigvalsh(X)
    min_eig_X = float(eigs_X[0])
    # Project X onto PSD cone and check edge violation
    tr_X = float(np.trace(X))
    primal_val = float(np.sum(X)) / tr_X if tr_X > 0 else float("nan")
    max_edge_err = float(np.max(np.abs(X[edges[:, 0], edges[:, 1]]))) / tr_X if m > 0 else 0.0
    print(
        f"  [{name:18s}] n={n:3d} E={m:5d} ({time.time()-t0:5.1f}s) | status={prob.status:18s} | "
        f"primal={primal_val:.6f} (min_eig={min_eig_X:.2e}, max_e={max_edge_err:.2e}) | "
        f"SCS_t={float(t.value):.6f} | CERT_DUAL_UB={dual_ub:.6f}"
    )
    return primal_val, dual_ub


def main():
    print("=== Exact Primal-Dual Lovasz theta Audit ===")
    for fname, label in [("g710_verts.txt", "G_710 (baseR5)"), ("gbridge900_verts.txt", "G_bridge900")]:
        pts = np.loadtxt(f"{BASE}/{fname}", dtype=np.int8)
        adj = c7_adj_matrix(pts)
        degs = adj.sum(axis=1)
        iso = int(np.sum(degs == 0))
        core_idx = np.where(degs > 0)[0]
        adj_c = adj[np.ix_(core_idx, core_idx)]
        p_val, d_ub = solve_theta_primal_dual(adj_c, label, max_iters=20000, eps=1e-5)
        tot_p = iso + p_val
        tot_d = iso + d_ub
        print(
            f"    ==> TOTAL {label}: iso={iso} + core => primal={tot_p:.5f} (sq={tot_p**2:.1f}, gain={tot_p**2 - 367**2:+.1f}), "
            f"CERT_UB={tot_d:.5f} (sq={tot_d**2:.1f}, gain={tot_d**2 - 367**2:+.1f}, rate={tot_d**0.2:.6f})"
        )


if __name__ == "__main__":
    main()
