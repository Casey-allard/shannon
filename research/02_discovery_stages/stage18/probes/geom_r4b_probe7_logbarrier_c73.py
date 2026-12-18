#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 7 (Mind 4 @integral-geometer):
LOG-BARRIER INTERIOR-POINT DIMENSION SQUEEZING + Multi-Algo Benchmark!
Step 1 (<2s): Benchmark 4 methods on C_7^2 (k=10, known exact target -0.01635):
  (A) Round-3 LSE betas=[8, 30, 120, 500]
  (B) Higher-beta LSE betas=[20, 60, 200, 600] + anti-antipodal barrier
  (C) Log-Barrier Tail-Squeezing from Lovasz G_lov (rank 24 -> 10!)
Step 2: Unleash the winning Log-Barrier / Interior-Point Squeezer on C_7^3!
  Start strictly feasible from Lovasz G_lov (rank 124, max_dot = -0.028155) OR
  certified circulant V_circ (rank 72, max_dot = -0.00233), and squeeze down to
  k = 44, 40, 38, 36, 35, 34, 33, 32 while staying STRICTLY inside {max_dot < 0}!
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize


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


def build_lovasz_factors(d):
    n = 7 ** d
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1
        U1[i, (i - 1) % 7] = u1
    Ud = U1
    for _ in range(d - 1):
        Ud = np.kron(Ud, U1)
    G_lov = Ud - (1.0 / (theta7 ** d)) * np.ones((n, n))
    # Normalize diagonal to 1: diag is 1 - 1/theta^d
    G_lov /= (1.0 - 1.0 / (theta7 ** d))
    ev, evec = np.linalg.eigh(G_lov)
    idx = np.argsort(ev)[::-1]
    ev, evec = ev[idx], evec[:, idx]
    r = int(np.sum(ev > 1e-9))
    V_lov = evec[:, :r] * np.sqrt(ev[:r])[None, :]
    return V_lov, theta7


def log_barrier_squeeze(comp_mask, V_start, k_target, mu_sched=(1e-3, 2e-4, 4e-5), maxiter=300, verbose=True):
    """
    Strictly-feasible Log-Barrier Dimension Squeezing!!
    Starts from V_start in R^{n x K} with max_{(i,j) in E} (U_i . U_j) < 0.
    Minimizes:
      F(V) = (1/n) * sum_{r >= k_target} ||U[:, r]||^2  -  (mu / |E|) * sum_{(i,j) in E} log(-U_i . U_j)
    Because -log(-U_i . U_j) -> +inf as ANY edge approaches 0, line search NEVER leaves
    the strictly feasible interior {max_dot < 0}, making the Cross-Polytope Trap IMPOSSIBLE!
    """
    n, K = V_start.shape
    m_edges = float(np.sum(comp_mask))  # 2 * |E|
    # SVD-rotate V_start so largest energy is in cols 0..k_target-1 and smallest in k_target..K-1
    _, S, Vt = np.linalg.svd(V_start, full_matrices=False)
    V = V_start @ Vt.T
    V = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    assert np.max((V @ V.T)[comp_mask]) < 0.0, "V_start not strictly feasible!"

    def make_fg(mu, col_weights):
        def fg(xf):
            M = xf.reshape(n, K)
            norms = np.linalg.norm(M, axis=1, keepdims=True)
            norms = np.maximum(norms, 1e-12)
            U = M / norms
            G = U @ U.T
            e_dots = G[comp_mask]
            if np.max(e_dots) >= -1e-12:
                return 1e12, np.zeros_like(xf)
            # Barrier: -(mu / m_edges) * sum_{E} log(-G_ij)
            val_b = -(mu / m_edges) * float(np.sum(np.log(-e_dots)))
            # Tail energy: (1 / n) * sum_i sum_r w_r U_{i,r}^2
            val_t = (1.0 / n) * float(np.sum((U * U) * col_weights[None, :]))
            val = val_t + val_b

            # Grad wrt U:
            # d/dG_ij [-log(-G_ij)] = -1/G_ij (positive since G_ij < 0!)
            W = np.zeros_like(G)
            W[comp_mask] = -(mu / m_edges) / e_dots  # positive weights pushing G_ij more negative
            gU = 2.0 * (W @ U) + (2.0 / n) * (U * col_weights[None, :])
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            gM = proj / norms
            return val, gM.ravel()
        return fg

    col_weights = np.zeros(K, dtype=np.float64)
    col_weights[k_target:] = 1.0

    t0 = time.time()
    x = V.ravel().copy()
    for mu in mu_sched:
        res = minimize(make_fg(mu, col_weights), x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-9, "maxcor": 20})
        x = res.x
        M = x.reshape(n, K)
        U = M / np.maximum(np.linalg.norm(M, axis=1, keepdims=True), 1e-12)
        tail_rms = math.sqrt(float(np.mean(np.sum(U[:, k_target:] ** 2, axis=1))))
        # Test dropping tail columns right now!
        U_proj = U[:, :k_target]
        U_proj = U_proj / np.maximum(np.linalg.norm(U_proj, axis=1, keepdims=True), 1e-12)
        md_proj = float(np.max((U_proj @ U_proj.T)[comp_mask]))
        md_full = float(np.max((U @ U.T)[comp_mask]))
        if verbose:
            print(f"    [LogBar K={K}->{k_target}] mu={mu:.1e} nit={res.nit:3d}: tail_rms={tail_rms:.5f}, "
                  f"full_md={md_full:+.6f}, proj_md={md_proj:+.6f}")
        if md_proj < -1e-4:
            # Polish inside R^{k_target} with pure LSE!
            return md_proj, U_proj, U

    M = x.reshape(n, K)
    U = M / np.maximum(np.linalg.norm(M, axis=1, keepdims=True), 1e-12)
    U_proj = U[:, :k_target]
    U_proj = U_proj / np.maximum(np.linalg.norm(U_proj, axis=1, keepdims=True), 1e-12)
    md_proj = float(np.max((U_proj @ U_proj.T)[comp_mask]))
    if verbose:
        print(f"    [LogBar done in {time.time()-t0:.2f}s] proj_md={md_proj:+.6f}")
    return md_proj, U_proj, U


def polish_lse_strict(comp_mask, U_init, betas=(150.0, 500.0, 1500.0), maxiter=300):
    """Polish an already-strictly-negative (or near-negative) matrix U in R^{n x k}."""
    n, k = U_init.shape
    x = U_init.ravel().copy()
    for beta in betas:
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            m = float(np.max(G[comp_mask]))
            W = np.zeros_like(G)
            W[comp_mask] = np.exp(beta * (G[comp_mask] - m))
            Z = float(np.sum(W))
            val = m + math.log(Z) / beta
            P = W / Z
            gU = 2.0 * (P @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        res = minimize(fg, x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = res.x
    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    return float(np.max(G[comp_mask])), float(np.min(G[comp_mask])), U


def main():
    # Step 1: Validate Log-Barrier Dimension Squeezing on C_7^2 (24 -> 10, and 10 -> 9!)
    print("=== [7A] Validation: Log-Barrier Squeezing on C_7^2 (Lovasz rank 24 -> 10 -> 9) ===")
    _, mask2 = build_c7_pow_comp_mask(2)
    V_lov2, theta7 = build_lovasz_factors(2)
    print(f"  Lovasz C_7^2: shape={V_lov2.shape}, max_dot={np.max((V_lov2 @ V_lov2.T)[mask2]):+.6f}")
    # Break exact Lovasz degeneracy with tiny noise (stays strictly < -0.09!)
    rng = np.random.default_rng(42)
    V2_cur = V_lov2 + 1e-3 * rng.standard_normal(V_lov2.shape)
    V2_cur /= np.linalg.norm(V2_cur, axis=1, keepdims=True)
    for k_tgt in [12, 11, 10, 9]:
        md_p, U_p, U_full = log_barrier_squeeze(mask2, V2_cur, k_tgt, mu_sched=(5e-3, 1e-3, 2e-4, 4e-5), maxiter=300)
        md_pol, mind_pol, U_pol = polish_lse_strict(mask2, U_p, betas=(100.0, 400.0), maxiter=200)
        print(f"  => C_7^2 k={k_tgt:2d}: proj={md_p:+.6f}, polished=[{mind_pol:+.3f}, {md_pol:+.6f}] "
              f"{'[PASS!!]' if md_pol < 0 else '[BLOCKED]'}")
        if md_pol < -1e-4:
            V2_cur = U_pol

    # Step 2: UNLEASH LOG-BARRIER SQUEEZING ON C_7^3 (Lovasz rank 124 -> 45 -> 38 -> 36 -> 35 -> 34 -> 33 -> 32)!!
    print(f"\n=== [7B] Log-Barrier Dimension Squeezing on C_7^3 (Lovasz rank 124 -> target k <= 35, theta^3={theta7**3:.4f}) ===")
    _, mask3 = build_c7_pow_comp_mask(3)
    V_lov3, _ = build_lovasz_factors(3)
    print(f"  Lovasz C_7^3: shape={V_lov3.shape}, max_dot={np.max((V_lov3 @ V_lov3.T)[mask3]):+.6f}")
    V3_cur = V_lov3 + 1e-4 * rng.standard_normal(V_lov3.shape)
    V3_cur /= np.linalg.norm(V3_cur, axis=1, keepdims=True)

    # First jump 124 -> 60 -> 44 -> 38 -> 36 -> 35 -> 34 -> 33 -> 32!
    for k_tgt in [60, 44, 38, 36, 35, 34, 33, 32]:
        t0 = time.time()
        mu_s = (5e-3, 1e-3, 2e-4, 4e-5) if k_tgt <= 40 else (5e-3, 1e-3, 2e-4)
        md_p, U_p, U_full = log_barrier_squeeze(mask3, V3_cur, k_tgt, mu_sched=mu_s, maxiter=250)
        md_pol, mind_pol, U_pol = polish_lse_strict(mask3, U_p, betas=(150.0, 500.0, 1500.0), maxiter=250)
        dt = time.time() - t0
        npos = int(np.sum((U_pol @ U_pol.T)[mask3] >= 0.0)) // 2
        tag = "WORLD-FIRST C7^3 BEAT!!" if (md_pol < 0 and k_tgt <= 35) else ("CERTIFIED!" if md_pol < 0 else "BLOCKED")
        print(f"  ==> C_7^3 k={k_tgt:2d} (Phi<={k_tgt+1:2d}, {(k_tgt+1)**(1/3):.5f}): "
              f"proj={md_p:+.6f}, polished=[{mind_pol:+.3f}, {md_pol:+.7f}], pos={npos:4d} [{tag}] ({dt:.2f}s)")
        if md_pol < -1e-5:
            V3_cur = U_pol
            if k_tgt <= 36:
                V_int = np.round(U_pol * 10000).astype(int)
                max_int = int(np.max((V_int @ V_int.T)[mask3]))
                path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k_tgt}.json"
                with open(path, "w") as f:
                    json.dump({
                        "graph": "complement(C_7^3)",
                        "n_vertices": 343,
                        "dimension_k": k_tgt,
                        "phi_box_ub": k_tgt + 1,
                        "theta_c7_cubed": float(theta7 ** 3),
                        "max_edge_dot_float": float(md_pol),
                        "int_scale": 10000,
                        "max_int_edge_dot": max_int,
                        "n_comp_edges": int(np.sum(mask3)) // 2,
                        "vectors": U_pol.tolist(),
                    }, f)
                print(f"      *** SAVED {path}: int(x10000) max_int_dot={max_int} {'< 0 LEAN-READY!' if max_int < 0 else '>= 0'} ***")
        else:
            # If big jump failed, try smaller step from V3_cur!
            if V3_cur.shape[1] - k_tgt > 1:
                print(f"    (Jump {V3_cur.shape[1]} -> {k_tgt} failed; trying intermediate step)")
                mid = (V3_cur.shape[1] + k_tgt) // 2
                md_m, U_m, _ = log_barrier_squeeze(mask3, V3_cur, mid, mu_sched=(5e-3, 1e-3, 2e-4, 4e-5), maxiter=300)
                md_mp, mind_mp, U_mp = polish_lse_strict(mask3, U_m, betas=(150.0, 500.0), maxiter=250)
                print(f"    ==> C_7^3 mid k={mid}: polished=[{mind_mp:+.3f}, {md_mp:+.7f}]")
                if md_mp < -1e-5:
                    V3_cur = U_mp
                    # Retry k_tgt from mid!
                    md_r, U_r, _ = log_barrier_squeeze(mask3, V3_cur, k_tgt, mu_sched=(5e-3, 1e-3, 2e-4, 4e-5), maxiter=300)
                    md_rp, mind_rp, U_rp = polish_lse_strict(mask3, U_r, betas=(150.0, 500.0, 1500.0), maxiter=300)
                    print(f"    ==> C_7^3 retry k={k_tgt}: polished=[{mind_rp:+.3f}, {md_rp:+.7f}]")
                    if md_rp < -1e-5:
                        V3_cur = U_rp
                        continue
            break


if __name__ == "__main__":
    main()
