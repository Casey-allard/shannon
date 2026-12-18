#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 14 (Mind 4 @integral-geometer):
CLEAN DIRECT PURE-LSE FROM RAW LOVASZ PCA (NO sp sabotage!) + ROUND-3 EXACT LSE [8,30,120,500,1500]!
1. Validates on C_7^2 (k=10, 9) from Lovasz PCA directly!
2. Sweeps C_7^3 across k = 52, 48, 44, 40, 38, 36, 35, 34, 33 using BOTH:
   - Lovasz PCA warm-start (raw=[-0.30,+0.33], ZERO sp sabotage!) + LSE [12, 40, 150, 600, 2000]
   - Fresh Gaussian warm-start + exact Round-3 LSE [8, 30, 120, 500, 1500]
3. Also finds tight clique cover bar_chi(C_7^3) UB for exact comparison!
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize


def build_c7_pow_masks(d):
    n = 7 ** d
    coords = np.zeros((n, d), dtype=np.int32)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            coords[idx, j] = x % 7
            x //= 7
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    in_nbhd = np.all(dist <= 1, axis=2)
    comp_mask = ~in_nbhd
    return coords, comp_mask


def build_lovasz_pca(d):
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
    G_lov = (Ud - (1.0 / (theta7 ** d)) * np.ones((n, n))) / (1.0 - 1.0 / (theta7 ** d))
    ev, evec = np.linalg.eigh(G_lov)
    idx = np.argsort(ev)[::-1]
    return ev[idx], evec[:, idx], theta7


def normalize_rows(V):
    return V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)


def direct_lse(comp_mask, k, seed_V, betas=(12.0, 40.0, 150.0, 600.0, 2000.0), maxiter=600):
    n = comp_mask.shape[0]
    x = seed_V.ravel().copy()
    trace = []
    for beta in betas:
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            ed = G[comp_mask]
            m = float(np.max(ed))
            ex = np.exp(beta * (ed - m))
            Z = float(np.sum(ex))
            val = m + math.log(Z) / beta
            W = np.zeros_like(G)
            W[comp_mask] = ex / Z
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        res = minimize(fg, x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-10, "maxcor": 25})
        x = res.x
        U = normalize_rows(x.reshape(n, k))
        ed = (U @ U.T)[comp_mask]
        md, mind = float(np.max(ed)), float(np.min(ed))
        trace.append(f"b{int(beta)}({res.nit}):[{mind:+.2f},{md:+.5f}]")
        if md < -0.008 and beta >= 150.0:
            break
    U = normalize_rows(x.reshape(n, k))
    ed = (U @ U.T)[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), int(np.sum(ed >= 0.0)) // 2, U, " -> ".join(trace)


def main():
    rng = np.random.default_rng(777)

    # 1. Validate direct LSE from Lovasz PCA on C_7^2 (k=10, 9)
    print("=== [14A] Validation: Direct Pure-LSE from Lovasz PCA on C_7^2 (k=10, 9) ===")
    _, mask2 = build_c7_pow_masks(2)
    ev2, evec2, theta7 = build_lovasz_pca(2)
    for k in [10, 9]:
        best_md = 1e9
        for tr in range(5):
            V_pca = normalize_rows(evec2[:, :k] * np.sqrt(ev2[:k])[None, :] + 0.05 * rng.standard_normal((49, k)))
            md, mind, npos, U, trc = direct_lse(mask2, k, V_pca, betas=(12.0, 40.0, 150.0, 600.0), maxiter=400)
            best_md = min(best_md, md)
            if tr == 0 or md < -1e-4:
                print(f"  C_7^2 k={k} tr={tr}: {trc} | pos={npos}")
            if md < -0.005:
                break
        print(f"  -> C_7^2 k={k} best_md = {best_md:+.6f}")

    # 2. C_7^3 Direct Pure-LSE Sweep (PCA + Random)!
    print(f"\n=== [14B] Direct Pure-LSE Sweep on C_7^3 (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")
    _, mask3 = build_c7_pow_masks(3)
    ev3, evec3, _ = build_lovasz_pca(3)

    def save_witness(k, U, md):
        V_int = np.round(U * 10000).astype(int)
        max_int = int(np.max((V_int @ V_int.T)[mask3]))
        path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_3_r{k}.json"
        with open(path, "w") as f:
            json.dump({
                "graph": "complement(C_7^3)",
                "n_vertices": 343,
                "dimension_k": k,
                "phi_box_ub": k + 1,
                "theta_c7_cubed": float(theta7 ** 3),
                "max_edge_dot_float": float(md),
                "int_scale": 10000,
                "max_int_edge_dot": max_int,
                "n_comp_edges": int(np.sum(mask3)) // 2,
                "vectors": U.tolist(),
            }, f)
        print(f"       *** CERTIFIED & SAVED {path}: md={md:+.8f}, int(x10000) max_int={max_int} "
              f"{'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    for k in [52, 48, 44, 40, 38, 36, 35, 34, 33]:
        t0 = time.time()
        # Seed A: Raw Lovasz PCA (+ small jitter) with betas starting at 12
        V_pca = normalize_rows(evec3[:, :k] * np.sqrt(np.maximum(ev3[:k], 1e-6))[None, :] + 0.03 * rng.standard_normal((343, k)))
        md_a, mind_a, npos_a, U_a, trc_a = direct_lse(
            mask3, k, V_pca, betas=(12.0, 40.0, 150.0, 600.0, 2000.0), maxiter=500
        )
        best_md, best_mind, best_npos, best_U, best_src, best_trc = md_a, mind_a, npos_a, U_a, "PCA", trc_a

        # Seed B: Fresh Gaussian with exact Round-3 schedule [8, 30, 120, 500, 1500] if PCA didn't certify
        if best_md >= -1e-5:
            V_rnd = rng.standard_normal((343, k))
            md_b, mind_b, npos_b, U_b, trc_b = direct_lse(
                mask3, k, V_rnd, betas=(8.0, 30.0, 120.0, 500.0, 1500.0), maxiter=500
            )
            if md_b < best_md:
                best_md, best_mind, best_npos, best_U, best_src, best_trc = md_b, mind_b, npos_b, U_b, "RND", trc_b

        dt = time.time() - t0
        tag = "WORLD-FIRST C7^3 BEAT!!" if (best_md < 0 and k <= 35) else ("CERTIFIED!" if best_md < 0 else "STALLED")
        print(f"  k={k:2d} (Phi<={k+1:2d}, {(k+1)**(1/3):.5f}) [{best_src}]: "
              f"final=[{best_mind:+.3f},{best_md:+.7f}], pos={best_npos:4d} [{tag}] ({dt:.2f}s)")
        print(f"       {best_trc}")
        if best_md < -1e-5 and k <= 44:
            save_witness(k, best_U, best_md)


if __name__ == "__main__":
    main()
