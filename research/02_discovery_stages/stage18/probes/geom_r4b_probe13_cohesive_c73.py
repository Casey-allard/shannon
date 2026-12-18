#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 13 (Mind 4 @integral-geometer):
COHESIVE DOUBLE-SIDED CORRIDOR + LOVASZ-PCA WARM-START for d_svc(complement(C_7^3))!!
Key geometric diagnosis from Probes 6-12:
  1. On C_7^3, |E(comp)| / |E(C_7^3)| = 54,194 / 4,459 = 12.15 : 1!
     Random initialization starts with E(C_7^3) dot products at 0, so pushing 54,194 comp edges
     negative dumps pairs to -1 (Cross-Polytope Trap) instead of aligning C_7^3 cliques (+0.55)!
  2. Initializing from Lovasz PCA (or warming up with C_7^3-edge cohesion -c_coh * sum_{E(C_7^3)} G_ij)
     puts C_7^3 edges at +0.55 and comp edges near -0.028, while keeping the lower wall w_low > 0
     PREVENTS snapping to -1.000!
Tests BOTH C_7^2 (k=10,9 validation) AND C_7^3 across k = 50, 44, 40, 38, 36, 35, 34, 33, 32!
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
    c7_mask = in_nbhd & ~np.eye(n, dtype=bool)
    return coords, comp_mask, c7_mask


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


def solve_cohesive_corridor(comp_mask, c7_mask, k, seed_V, stages):
    """
    Stages: list of (mode, beta, tau, lo, w_low, w_coh, iters)
    mode = 'sp' (corridor softplus) or 'lse' (log-sum-exp with optional lower wall & cohesion).
    """
    n = comp_mask.shape[0]
    m_comp = float(np.sum(comp_mask))
    m_c7 = float(np.sum(c7_mask))
    x = seed_V.ravel().copy()

    def sp_sig(z):
        sp = np.maximum(z, 0.0) + np.log1p(np.exp(-np.abs(z)))
        sig = np.where(z >= 0, 1.0 / (1.0 + np.exp(-z)), np.exp(z) / (1.0 + np.exp(z)))
        return sp, sig

    def make_sp_fg(beta, tau, lo, w_low, w_coh):
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            ed = G[comp_mask]
            sp_hi, sig_hi = sp_sig(beta * (ed + tau))
            val = float(np.sum(sp_hi)) / (beta * m_comp)
            W = np.zeros_like(G)
            W[comp_mask] = sig_hi / m_comp
            if w_low > 0.0:
                sp_lo, sig_lo = sp_sig(beta * (lo - ed))
                val += w_low * float(np.sum(sp_lo)) / (beta * m_comp)
                W[comp_mask] -= (w_low / m_comp) * sig_lo
            if w_coh > 0.0:
                val -= (w_coh / m_c7) * float(np.sum(G[c7_mask]))
                W[c7_mask] -= w_coh / m_c7
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    def make_lse_fg(beta, lo, w_low, w_coh):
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
            if w_low > 0.0:
                sp_lo, sig_lo = sp_sig(40.0 * (lo - ed))
                val += w_low * float(np.sum(sp_lo)) / (40.0 * m_comp)
                W[comp_mask] -= (w_low / m_comp) * sig_lo
            if w_coh > 0.0:
                val -= (w_coh / m_c7) * float(np.sum(G[c7_mask]))
                W[c7_mask] -= w_coh / m_c7
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    log = []
    for mode, beta, tau, lo, w_low, w_coh, iters in stages:
        fn = make_sp_fg(beta, tau, lo, w_low, w_coh) if mode == "sp" else make_lse_fg(beta, lo, w_low, w_coh)
        res = minimize(fn, x, jac=True, method="L-BFGS-B",
                       options={"maxiter": iters, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = res.x
        U = normalize_rows(x.reshape(n, k))
        G = U @ U.T
        ed = G[comp_mask]
        md, mind = float(np.max(ed)), float(np.min(ed))
        log.append(f"{mode}({res.nit}):[{mind:+.2f},{md:+.5f}]")
        if mode == "lse" and w_low == 0.0 and w_coh == 0.0 and md < -0.008:
            break

    U = normalize_rows(x.reshape(n, k))
    G = U @ U.T
    ed = G[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), int(np.sum(ed >= 0.0)) // 2, U, " -> ".join(log)


def main():
    rng = np.random.default_rng(2026)

    # 1. Validation on C_7^2 (k=10, 9) using Lovasz PCA + Cohesive Corridor!
    print("=== [13A] Validation: Cohesive Corridor + Lovasz PCA on C_7^2 (k=10, 9) ===")
    _, mask2, c7_2 = build_c7_pow_masks(2)
    ev2, evec2, theta7 = build_lovasz_pca(2)
    for k in [10, 9]:
        V_pca = normalize_rows(evec2[:, :k] * np.sqrt(ev2[:k])[None, :] + 0.05 * rng.standard_normal((49, k)))
        md, mind, npos, U, lg = solve_cohesive_corridor(
            mask2, c7_2, k, V_pca,
            stages=[
                ("sp",  40.0, 0.05, -0.65, 1.0, 0.03, 250),
                ("lse", 60.0, 0.0,  -0.75, 0.5, 0.01, 250),
                ("lse", 150.0, 0.0, -0.80, 0.0, 0.0,  300),
                ("lse", 500.0, 0.0, -0.80, 0.0, 0.0,  300),
            ]
        )
        print(f"  C_7^2 k={k}: {lg} | final=[{mind:+.3f},{md:+.6f}] pos={npos}")

    # 2. C_7^3 Sweep! First print raw PCA stats, then Cohesive Corridor on k = 56, 48, 44, 40, 38, 36, 35, 34, 33!
    print(f"\n=== [13B] Cohesive Corridor + Lovasz PCA on C_7^3 (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")
    _, mask3, c7_3 = build_c7_pow_masks(3)
    ev3, evec3, _ = build_lovasz_pca(3)
    for k in [56, 48, 44, 40, 38, 36, 35, 34, 33]:
        t0 = time.time()
        V_pca = normalize_rows(evec3[:, :k] * np.sqrt(np.maximum(ev3[:k], 1e-6))[None, :] + 0.03 * rng.standard_normal((343, k)))
        G_raw = V_pca @ V_pca.T
        raw_md, raw_mind = float(np.max(G_raw[mask3])), float(np.min(G_raw[mask3]))
        raw_c7 = float(np.mean(G_raw[c7_3]))
        tau = 1.0 / k
        md, mind, npos, U, lg = solve_cohesive_corridor(
            mask3, c7_3, k, V_pca,
            stages=[
                ("sp",   50.0, tau,  -0.45, 2.0, 0.02, 300),
                ("lse",  60.0, 0.0,  -0.55, 1.0, 0.005, 300),
                ("lse", 200.0, 0.0,  -0.75, 0.3, 0.0,  350),
                ("lse", 600.0, 0.0,  -0.80, 0.0, 0.0,  350),
                ("lse",1800.0, 0.0,  -0.80, 0.0, 0.0,  300),
            ]
        )
        dt = time.time() - t0
        tag = "WORLD-FIRST C7^3 BEAT!!" if (md < 0 and k <= 35) else ("CERTIFIED!" if md < 0 else "STALLED")
        print(f"  k={k:2d} (raw=[{raw_mind:+.2f},{raw_md:+.3f}], c7avg={raw_c7:+.2f}) -> "
              f"final=[{mind:+.3f},{md:+.7f}] pos={npos:4d} [{tag}] ({dt:.2f}s)")
        print(f"       trace: {lg}")
        if md < -1e-5 and k <= 40:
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
            print(f"       *** SAVED {path}: int(x10000) max_int_dot={max_int} {'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")


if __name__ == "__main__":
    main()
