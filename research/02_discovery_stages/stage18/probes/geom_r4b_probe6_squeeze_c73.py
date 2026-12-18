#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 6 (Mind 4 @integral-geometer):
INTERIOR-POINT CONTINUOUS DIMENSION SQUEEZING for d_svc(complement(C_7^3))!!
Completely eliminates the Cross-Polytope Trap by:
  1. Starting STRICTLY INSIDE the feasible set {max_dot < 0} from a certified
     clique-cover regular simplex (min_dot == max_dot == -1/(chi-1) < 0, ZERO antipodes!).
  2. Validating the exact dimension-squeezer on C_7^2 (12-dim simplex -> 11 -> 10 -> 9)!
  3. Squeezing C_7^3 continuously from k_start = chi_bar(C_7^3) - 1 down 1 dimension at a time:
     rotate via SVD so col (k-1) has smallest singular value, then minimize:
       LSE_beta(U) + lam * sum_i U[i, k-1]^2   (keeping max_dot < 0!)
     until col (k-1) vanishes, then drop col (k-1) and polish max_dot < 0 in R^{k-1}!
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize, milp, LinearConstraint, Bounds


def build_c7_pow_comp_mask(d):
    n = 7 ** d
    coords = np.zeros((n, d), dtype=np.int32)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            coords[idx, j] = x % 7
            x //= 7
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    comp_mask = ~np.all(dist <= 1, axis=2)
    return coords, comp_mask


def clique_cover_simplex(d, time_limit=3.0):
    """
    Find a small clique cover of C_7^d (covering Z_7^d by 2^d cubes x + {0,1}^d)
    via HiGHS MILP, and build the exact regular-simplex strict vector coloring in R^{m-1}!
    """
    n = 7 ** d
    coords, comp_mask = build_c7_pow_comp_mask(d)
    # Build incidence matrix A[v, c] = 1 iff vertex v in cube c + {0,1}^d
    A = np.zeros((n, n), dtype=np.float64)
    offsets = np.array(np.meshgrid(*([[0, 1]] * d))).T.reshape(-1, d)
    # Map coord tuple to idx
    mults = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    for c_idx in range(n):
        pts = (coords[c_idx][None, :] + offsets) % 7
        v_idxs = pts @ mults
        A[v_idxs, c_idx] = 1.0

    # Solve min sum x_c s.t. A x >= 1, x in {0,1}
    res = milp(c=np.ones(n), integrality=np.ones(n),
               bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(A, np.ones(n), np.full(n, np.inf)),
               options={"time_limit": time_limit})
    if res.x is None:
        # Fallback greedy cover
        uncov = set(range(n))
        chosen = []
        while uncov:
            best_c = max(range(n), key=lambda c: len(uncov.intersection(np.where(A[:, c] > 0.5)[0])))
            chosen.append(best_c)
            uncov -= set(np.where(A[:, best_c] > 0.5)[0])
    else:
        chosen = np.where(res.x > 0.5)[0].tolist()
    m = len(chosen)
    # Assign each vertex to one covering clique
    color = np.zeros(n, dtype=int)
    for v in range(n):
        for ci, c_idx in enumerate(chosen):
            if A[v, c_idx] > 0.5:
                color[v] = ci
                break
    # Build exact regular simplex in R^{m-1} (m vertices with dot product -1/(m-1))
    # Via Helmert orthogonal basis of {x in R^m : sum x = 0}
    G_simp = np.full((m, m), -1.0 / (m - 1))
    np.fill_diagonal(G_simp, 1.0)
    ev, evec = np.linalg.eigh(G_simp)
    idx = np.argsort(ev)[::-1][:m - 1]
    S_pts = evec[:, idx] * np.sqrt(ev[idx])[None, :]  # (m, m-1), unit rows, pairwise dot = -1/(m-1)
    V = S_pts[color]
    G = V @ V.T
    md = float(np.max(G[comp_mask]))
    print(f"  [Clique Cover C_7^{d}] m={m} cliques -> exact regular simplex in R^{m-1}, max_dot={md:+.6f} (status={res.status})")
    return V, m


def make_lse_penalty_fg(comp_mask, k, beta, lam_last=0.0, lam_anti=0.0):
    n = comp_mask.shape[0]
    mask_f = comp_mask.astype(np.float64)

    def fg(xf):
        V = xf.reshape(n, k)
        norms = np.linalg.norm(V, axis=1, keepdims=True)
        norms = np.maximum(norms, 1e-12)
        U = V / norms
        G = U @ U.T
        m = float(np.max(G[comp_mask]))
        W = np.zeros_like(G)
        W[comp_mask] = np.exp(beta * (G[comp_mask] - m))
        Z = float(np.sum(W))
        val = m + math.log(Z) / beta
        P = W / Z
        gU = 2.0 * (P @ U)
        if lam_last > 0.0:
            # Penalty on last column squared norm (averaged over n)
            col = U[:, -1]
            val += (lam_last / n) * float(np.sum(col * col))
            gU[:, -1] += (2.0 * lam_last / n) * col
        if lam_anti > 0.0:
            # Soft repulsion against going below -0.35 (forbids cross-polytope!)
            below = np.maximum(0.0, -0.35 - G) * mask_f
            val += 0.5 * lam_anti * float(np.sum(below * below))
            gU -= 2.0 * lam_anti * (below @ U)
        proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
        gV = proj / norms
        return val, gV.ravel()
    return fg


def polish_in_k(comp_mask, U_init, betas=(150.0, 500.0, 1500.0), maxiter=350, stop_below=-0.012):
    n, k = U_init.shape
    x = U_init.ravel().copy()
    for beta in betas:
        res = minimize(make_lse_penalty_fg(comp_mask, k, beta, 0.0, 0.0),
                       x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = res.x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        md = float(np.max((U @ U.T)[comp_mask]))
        if md < stop_below:
            break
    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    return float(np.max(G[comp_mask])), float(np.min(G[comp_mask])), U


def squeeze_one_dim(comp_mask, U_cur, beta=250.0, lams=(0.05, 0.25, 1.0, 4.0), maxiter=250):
    """
    Given certified strict vector coloring U_cur in R^{n x k} (max_dot < 0),
    continuously squeeze its smallest principal component to zero and drop to R^{n x (k-1)}!
    """
    n, k = U_cur.shape
    # Rotate into principal axes so column k-1 has smallest energy!
    _, S, Vt = np.linalg.svd(U_cur, full_matrices=False)
    U = U_cur @ Vt.T  # preserves Gram matrix U U^T identically!
    x = U.ravel().copy()
    for lam in lams:
        res = minimize(make_lse_penalty_fg(comp_mask, k, beta, lam_last=lam, lam_anti=0.0),
                       x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = res.x
        V = x.reshape(n, k)
        U_tmp = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        # Check if simply dropping col k-1 ALREADY gives negative max_dot!
        U_drop = U_tmp[:, :-1]
        U_drop = U_drop / np.maximum(np.linalg.norm(U_drop, axis=1, keepdims=True), 1e-12)
        md_drop = float(np.max((U_drop @ U_drop.T)[comp_mask]))
        if md_drop < -0.002:
            # Already strictly feasible in R^{k-1}! Polish slightly!
            md_p, mind_p, U_p = polish_in_k(comp_mask, U_drop, betas=(250.0, 700.0), maxiter=200, stop_below=-0.015)
            return md_p, mind_p, U_p

    # Drop last column and polish deeply in R^{k-1}
    V = x.reshape(n, k)
    U_drop = V[:, :-1]
    U_drop = U_drop / np.maximum(np.linalg.norm(U_drop, axis=1, keepdims=True), 1e-12)
    return polish_in_k(comp_mask, U_drop, betas=(150.0, 450.0, 1200.0, 3000.0), maxiter=400, stop_below=-0.010)


def run_squeeze_chain(d, k_target_min, save_le=0):
    coords, comp_mask = build_c7_pow_comp_mask(d)
    n = 7 ** d
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

    V_simp, m = clique_cover_simplex(d, time_limit=3.0)
    # Break exact simplex degeneracy with tiny jitter (keeps max_dot < -0.018!)
    rng = np.random.default_rng(2026 + d)
    U = V_simp + 1e-3 * rng.standard_normal(V_simp.shape)
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    md, mind, U = polish_in_k(comp_mask, U, betas=(150.0,), maxiter=150, stop_below=-0.025)
    k = U.shape[1]
    print(f"  Start C_7^{d} at k={k:2d}: max_dot={md:+.6f}, min_dot={mind:+.4f}")

    best_k = k
    best_U = U.copy()
    best_md = md

    while k > k_target_min:
        t0 = time.time()
        md_new, mind_new, U_new = squeeze_one_dim(comp_mask, U,
                                                  beta=200.0 if d == 2 else 300.0,
                                                  lams=(0.05, 0.2, 0.8, 3.0),
                                                  maxiter=180 if d == 2 else 200)
        k_new = k - 1
        dt = time.time() - t0
        npos = int(np.sum((U_new @ U_new.T)[comp_mask] >= 0.0)) // 2
        tag = "CERTIFIED BEAT!" if (md_new < 0 and (k_new + 1) < theta7 ** d) else ("CERTIFIED!" if md_new < 0 else "PINCHED OFF")
        print(f"  k={k:2d} -> {k_new:2d} (Phi<={k_new+1:2d}, {(k_new+1)**(1/d):.5f}): "
              f"max_dot={md_new:+.7f}, min_dot={mind_new:+.3f}, pos={npos:4d} [{tag}] ({dt:.2f}s)")
        if md_new < -1e-6:
            U = U_new
            k = k_new
            best_k, best_U, best_md = k, U.copy(), md_new
            if save_le > 0 and k <= save_le:
                V_int = np.round(U * 10000).astype(int)
                max_int = int(np.max((V_int @ V_int.T)[comp_mask]))
                path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_{d}_r{k}.json"
                with open(path, "w") as f:
                    json.dump({
                        "graph": f"complement(C_7^{d})",
                        "n_vertices": n,
                        "dimension_k": k,
                        "phi_box_ub": k + 1,
                        "theta_c7_pow": float(theta7 ** d),
                        "max_edge_dot_float": float(md_new),
                        "int_scale": 10000,
                        "max_int_edge_dot": max_int,
                        "n_comp_edges": int(np.sum(comp_mask)) // 2,
                        "vectors": U.tolist(),
                    }, f)
                print(f"    *** SAVED {path}: int(x10000) max_int_dot={max_int} {'< 0 LEAN-READY!' if max_int < 0 else '>= 0'} ***")
        else:
            # Try one slower/finer squeeze before declaring pinch-off!
            md2, mind2, U2 = squeeze_one_dim(comp_mask, U,
                                             beta=500.0,
                                             lams=(0.02, 0.08, 0.25, 0.8, 2.5, 8.0),
                                             maxiter=350)
            npos2 = int(np.sum((U2 @ U2.T)[comp_mask] >= 0.0)) // 2
            print(f"    [retry slow squeeze] k={k} -> {k_new}: max_dot={md2:+.7f}, min_dot={mind2:+.3f}, pos={npos2:4d}")
            if md2 < -1e-6:
                U = U2
                k = k_new
                best_k, best_U, best_md = k, U.copy(), md2
                if save_le > 0 and k <= save_le:
                    V_int = np.round(U * 10000).astype(int)
                    max_int = int(np.max((V_int @ V_int.T)[comp_mask]))
                    path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_{d}_r{k}.json"
                    with open(path, "w") as f:
                        json.dump({
                            "graph": f"complement(C_7^{d})",
                            "n_vertices": n,
                            "dimension_k": k,
                            "phi_box_ub": k + 1,
                            "theta_c7_pow": float(theta7 ** d),
                            "max_edge_dot_float": float(md2),
                            "int_scale": 10000,
                            "max_int_edge_dot": max_int,
                            "n_comp_edges": int(np.sum(comp_mask)) // 2,
                            "vectors": U.tolist(),
                        }, f)
                    print(f"    *** SAVED {path}: int(x10000) max_int_dot={max_int} {'< 0 LEAN-READY!' if max_int < 0 else '>= 0'} ***")
            else:
                break
    print(f"==> FINAL BEST FOR C_7^{d}: k = {best_k} (Phi_Box <= {best_k+1}, {(best_k+1)**(1/d):.6f} vs theta={theta7:.6f}), max_dot={best_md:+.7f}\n")


if __name__ == "__main__":
    print("=== [6A] Validation of Interior-Point Dimension Squeezing on C_7^2 ===")
    run_squeeze_chain(2, k_target_min=8, save_le=0)
    print("=== [6B] Interior-Point Dimension Squeezing on C_7^3 (TARGET: k <= 35 => Phi_Box <= 36 < 36.5173!) ===")
    run_squeeze_chain(3, k_target_min=31, save_le=36)
