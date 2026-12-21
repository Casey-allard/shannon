#!/usr/bin/env python3
r"""PSD sign-rank / box secant r_+(Q_H) numerical search.

r_+(G) = min{rank X: X PSD, X_uu>0, X_uv<0 on every non-edge uv}.
For Q_H (49 vertices, 26-regular, 637 edges, 539 non-edges, alpha=4, theta=5.216754752740535):
alpha<=1+r_+ gives r_+>=3.  We search r=3..9 for unit vectors V in R^{49 x r}
with all non-edge Gram entries < 0 (then X=VV^T is a valid rank-r fit).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_box_secant.py
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import qh_common_copy as qh

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_Q = 5.216754752740535


def get_data():
    verts, A = qh.adjacency_Q(qh.B_LINES[0])
    N = len(verts)
    non = (~A) & (~np.eye(N, dtype=bool))
    return verts, A.astype(int), non


def objective_and_grad(x, N, r, non, beta, lam_off=0.0):
    V = x.reshape(N, r)
    nrm = np.linalg.norm(V, axis=1, keepdims=True)
    U = V / np.maximum(nrm, 1e-12)
    G = U @ U.T
    vals = G[non]
    mx = float(vals.max())
    w = np.exp(beta * (vals - mx))
    Z = float(w.sum())
    val = mx + math.log(Z) / beta
    # d val / d G_ij = w_ij / Z on nonedges (non symmetric? non is symmetric, w symmetric)
    W = np.zeros((N, N))
    W[non] = w / Z
    # gradient wrt U: 2 W U
    gU = 2.0 * (W @ U)
    # project to tangent of unit sphere
    gU = gU - np.sum(gU * U, axis=1, keepdims=True) * U
    gV = gU / np.maximum(nrm, 1e-12)
    return val, gV.ravel()


def search(r, N, non, seed=0, beta_sched=(4.0, 12.0, 40.0, 120.0), n_restarts=10, maxiter=400):
    rng = np.random.default_rng(seed)
    best = (1e9, None)
    for s in range(n_restarts):
        if s == 0:
            V0 = rng.standard_normal((N, r))
        elif s < 4:
            V0 = rng.standard_normal((N, r)) * 0.3
        else:
            V0 = rng.standard_normal((N, r)) / math.sqrt(r)
        V0 = V0 / np.maximum(np.linalg.norm(V0, axis=1, keepdims=True), 1e-12)
        x = V0.ravel()
        for beta in beta_sched:
            res = minimize(objective_and_grad, x, args=(N, r, non, beta), method="L-BFGS-B", jac=True,
                           options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-10})
            x = res.x
        V = x.reshape(N, r)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        G = U @ U.T
        md = float(G[non].max())
        if md < best[0]:
            best = (md, U.copy())
        if best[0] < -1e-7:
            # keep going a bit to polish, but could break
            pass
    return best


def main():
    verts, A, non = get_data()
    N = A.shape[0]
    out = {"theta_Q": THETA_Q, "n_vertices": int(N), "n_edges": int(A.sum() // 2),
           "n_nonedges": int(non.sum() // 2), "alpha": 4, "r_plus_lower_alpha_minus_1": 3,
           "rank_r_searches": {}}
    for r in range(3, 10):
        md, U = search(r, N, non, seed=100 + r, n_restarts=8)
        G = U @ U.T
        valid = bool(md < 0 and np.max(np.abs(np.diag(G) - 1)) < 1e-9 and (np.linalg.matrix_rank(G, tol=1e-7) == r))
        out["rank_r_searches"][str(r)] = {
            "best_max_nonedge_dot": md,
            "valid_strict_minus": valid,
            "phi_box_if_valid": (r + 1) if valid else None,
            "below_theta_q_finite_level": bool(valid and (r + 1) < THETA_Q),
        }
        print("r", r, "best max nonedge dot", md, "valid", valid, flush=True)
        if valid and r <= 5:
            # store witness vector matrix
            np.save(OUT / f"qh_box_witness_rank{r}.npy", U)
    # write witness for the best valid rank (if any)
    valid_ranks = [(r, out["rank_r_searches"][str(r)]["best_max_nonedge_dot"]) for r in range(3, 10)
                   if out["rank_r_searches"][str(r)]["valid_strict_minus"]]
    out["valid_ranks_found"] = valid_ranks
    out["best_valid_rank"] = min([r for r, _ in valid_ranks]) if valid_ranks else None
    out["finite_level_only_note"] = ("1+r_+ is not submultiplicative; a rank r<=4 fit gives "
                                      "Phi_box(Q)<=5<theta(Q)=5.21675 at finite level only, "
                                      "NOT an all-n Theta bound.")
    (OUT / "qh_box_secant.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
