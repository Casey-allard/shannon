#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 4 (Mind 4 @integral-geometer):
Defeating the Cross-Polytope Trap to PIN d_svc(complement(C_7^3))!!
Strategy:
  1. Anti-Cross-Polytope Uniform-Simplex Initialization:
       L_unif(V) = sum_{(i,j) in E(comp)} (v_i . v_j + c)^2   (c = 1/k)
     which FORBIDS antipodal (-1) pairs and packs all 54,194 edges near -1/k!
  2. Smooth LSE Minimax Homotopy (beta = 30 -> 100 -> 300 -> 1000 -> 3000) + exact
     diagnostic of min_edge_dot, max_edge_dot, nit, termination status!
  3. Stepwise rank compression (k = 48 -> 44 -> 40 -> 38 -> 36 -> 35 -> 34 -> 33 -> 32)
     using top-(k_next) SVD projection of the certified k_prev witness!
"""
import json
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


def solve_uniform_then_lse(comp_mask, k, V_init, beta_sched=(40.0, 150.0, 500.0, 1500.0),
                           iters_unif=500, iters_lse=600, c_target=None):
    n = comp_mask.shape[0]
    mask_f = comp_mask.astype(np.float64)
    if c_target is None:
        c_target = 1.0 / k  # exact regular-simplex target -1/k!

    def normalize(V):
        norms = np.linalg.norm(V, axis=1, keepdims=True)
        norms = np.maximum(norms, 1e-12)
        return V / norms, norms

    def unif_fg(x):
        V = x.reshape(n, k)
        Vh, norms = normalize(V)
        G = Vh @ Vh.T
        diff = (G + c_target) * mask_f
        loss = 0.5 * np.sum(diff * diff)
        g_vh = 2.0 * (diff @ Vh)
        dot = np.sum(g_vh * Vh, axis=1, keepdims=True)
        g_v = (g_vh - dot * Vh) / norms
        return float(loss), g_v.ravel()

    def lse_fg(x, beta, anti_antipodal=0.0):
        V = x.reshape(n, k)
        Vh, norms = normalize(V)
        G = Vh @ Vh.T
        m = np.max(G[comp_mask])
        W = np.zeros_like(G)
        W[comp_mask] = np.exp(beta * (G[comp_mask] - m))
        Z = np.sum(W)
        loss = m + np.log(Z) / beta
        P = W / Z
        g_vh = 2.0 * (P @ Vh)
        if anti_antipodal > 0.0:
            # Penalize edges more negative than -0.15 so cross-polytope cannot form!
            below = np.maximum(0.0, -0.15 - G) * mask_f
            loss += 0.5 * anti_antipodal * np.sum(below * below)
            g_vh -= 2.0 * anti_antipodal * (below @ Vh)
        dot = np.sum(g_vh * Vh, axis=1, keepdims=True)
        g_v = (g_vh - dot * Vh) / norms
        return float(loss), g_v.ravel()

    t0 = time.time()
    x = V_init.ravel().copy()
    if iters_unif > 0:
        ru = minimize(unif_fg, x, jac=True, method="L-BFGS-B",
                      options={"maxiter": iters_unif, "ftol": 1e-14, "gtol": 1e-9, "maxcor": 20})
        x = ru.x
    Vh, _ = normalize(x.reshape(n, k))
    G0 = Vh @ Vh.T
    md0, mind0 = float(np.max(G0[comp_mask])), float(np.min(G0[comp_mask]))

    # LSE stages: first with mild anti-antipodal barrier, then pure LSE
    stage_log = []
    for idx_b, beta in enumerate(beta_sched):
        aa = 0.01 if idx_b == 0 else 0.0
        rl = minimize(lse_fg, x, args=(beta, aa), jac=True, method="L-BFGS-B",
                      options={"maxiter": iters_lse, "ftol": 0.0, "gtol": 1e-10, "maxcor": 25})
        x = rl.x
        Vh, _ = normalize(x.reshape(n, k))
        G = Vh @ Vh.T
        md = float(np.max(G[comp_mask]))
        mind = float(np.min(G[comp_mask]))
        stage_log.append(f"b{int(beta)}({rl.nit}):{md:+.5f}")
        if md < -0.008 and idx_b >= 1:
            break

    Vh, _ = normalize(x.reshape(n, k))
    G = Vh @ Vh.T
    md = float(np.max(G[comp_mask]))
    mind = float(np.min(G[comp_mask]))
    npos = int(np.sum(G[comp_mask] >= 0.0)) // 2
    dt = time.time() - t0
    print(f"  k={k:2d} (Phi<={k+1:2d}): init=[{mind0:+.3f},{md0:+.4f}] -> {' '.join(stage_log)} "
          f"| final=[{mind:+.3f},{md:+.7f}] pos={npos:4d} ({dt:.2f}s)")
    return md, npos, Vh


def main():
    coords, comp_mask = build_c7_pow_comp_mask(3)
    n = 343
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

    # First verify our solver on C_7^2 at k=10 (sanity check!)
    _, mask2 = build_c7_pow_comp_mask(2)
    rng = np.random.default_rng(777)
    print("=== [4A] Sanity check on complement(C_7^2) at k=10 ===")
    md2, _, _ = solve_uniform_then_lse(mask2, 10, rng.standard_normal((49, 10)),
                                       beta_sched=(30.0, 120.0, 400.0), iters_unif=300, iters_lse=400)
    print(f"  C_7^2 k=10 sanity: max_dot = {md2:+.7f} ({'PASS!' if md2 < 0 else 'FAIL'})")

    # Build Lovasz Gram matrix U_7^{x3} - theta^{-3} J
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1; U1[i, (i - 1) % 7] = u1
    U3 = np.kron(np.kron(U1, U1), U1)
    G_lov = U3 - (1.0 / (theta7 ** 3)) * np.ones((n, n))
    evals, evecs = np.linalg.eigh(G_lov)
    idx = np.argsort(evals)[::-1]
    evals, evecs = evals[idx], evecs[:, idx]

    print(f"\n=== [4B] Anti-Cross-Polytope Stepwise Compression Sweep on complement(C_7^3) (theta^3={theta7**3:.4f}) ===")
    best_witnesses = {}

    def maybe_save(k, V, md):
        if md < -1e-5:
            V_int = np.round(V * 10000).astype(int)
            max_int = int(np.max((V_int @ V_int.T)[comp_mask]))
            best_witnesses[k] = (md, max_int, V)
            if k <= 36:
                path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k}.json"
                with open(path, "w") as f:
                    json.dump({
                        "graph": "complement(C_7^3)",
                        "n_vertices": n,
                        "dimension_k": k,
                        "phi_box_ub": k + 1,
                        "theta_c7_cubed": float(theta7 ** 3),
                        "max_edge_dot_float": float(md),
                        "int_scale": 10000,
                        "max_int_edge_dot": max_int,
                        "n_comp_edges": int(np.sum(comp_mask)) // 2,
                        "vectors": V.tolist(),
                    }, f)
                print(f"    *** SAVED {path}: max_dot={md:.8f}, int(x10000) max_int_dot={max_int} ***")

    # Stepwise sweep DOWN from k=48 -> 42 -> 38 -> 36 -> 35 -> 34 -> 33 -> 32!
    prev_V = None
    for k in [48, 42, 38, 36, 35, 34, 33, 32]:
        if prev_V is not None:
            # SVD compress previous certified witness down to k!
            U, S, _ = np.linalg.svd(prev_V, full_matrices=False)
            V_init = U[:, :k] * S[:k][None, :] + 0.015 * rng.standard_normal((n, k))
            md, npos, V_opt = solve_uniform_then_lse(
                comp_mask, k, V_init,
                beta_sched=(40.0, 150.0, 500.0, 1500.0),
                iters_unif=200, iters_lse=500, c_target=1.0 / k
            )
        else:
            V_init = evecs[:, :k] * np.sqrt(evals[:k])[None, :] + 0.02 * rng.standard_normal((n, k))
            md, npos, V_opt = solve_uniform_then_lse(
                comp_mask, k, V_init,
                beta_sched=(40.0, 150.0, 500.0, 1500.0),
                iters_unif=350, iters_lse=500, c_target=1.0 / k
            )
        if md < -1e-5:
            prev_V = V_opt
            maybe_save(k, V_opt, md)
        else:
            # Retry from fresh random Gaussian with full uniform init!
            V_rand = rng.standard_normal((n, k))
            md2, npos2, V_opt2 = solve_uniform_then_lse(
                comp_mask, k, V_rand,
                beta_sched=(40.0, 150.0, 500.0, 1500.0),
                iters_unif=400, iters_lse=600, c_target=1.0 / k
            )
            if md2 < -1e-5:
                prev_V = V_opt2
                maybe_save(k, V_opt2, md2)
            else:
                print(f"  [STALLED at k={k}]: best max_dot = {min(md, md2):+.7f}")
                if k <= 34:
                    break


if __name__ == "__main__":
    main()
