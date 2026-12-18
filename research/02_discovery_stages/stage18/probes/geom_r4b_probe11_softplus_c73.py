#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 11 (Mind 4 @integral-geometer):
Shifted-Softplus (ZERO reward for antipodes G_ij < -tau -> IMMUNE to Cross-Polytope Trap!)
+ Exact Round-3 LSE benchmark on C_7^2 (k=10,9) -> then decisive sweep on C_7^3 (k=48..32)!!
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


def solve_shifted_softplus(comp_mask, k, seed_V, tau_sched, maxiter=400, lse_polish=True):
    """
    Minimizes sum_{(i,j) in E} softplus(beta * (G_ij + tau)) / beta
    followed by LSE polish once max_dot approaches 0!
    Wait: for G_ij < -tau - 5/beta, sigmoid(beta*(G_ij + tau)) = 0 -> ZERO force pulling toward -1!
    """
    n = comp_mask.shape[0]
    x = seed_V.ravel().copy()

    def make_sp_fg(beta, tau):
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            z = beta * (G[comp_mask] + tau)
            # Numerically stable softplus: max(z,0) + log1p(exp(-|z|))
            sp = np.maximum(z, 0.0) + np.log1p(np.exp(-np.abs(z)))
            val = float(np.sum(sp)) / beta
            # sigmoid(z)
            sig = np.where(z >= 0, 1.0 / (1.0 + np.exp(-z)), np.exp(z) / (1.0 + np.exp(z)))
            W = np.zeros_like(G)
            W[comp_mask] = sig
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    def make_lse_fg(beta):
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            ed = G[comp_mask]
            m = float(np.max(ed))
            W = np.zeros_like(G)
            W[comp_mask] = np.exp(beta * (ed - m))
            Z = float(np.sum(W))
            val = m + math.log(Z) / beta
            P = W / Z
            gU = 2.0 * (P @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    for beta, tau, iters in tau_sched:
        res = minimize(make_sp_fg(beta, tau), x, jac=True, method="L-BFGS-B",
                       options={"maxiter": iters, "ftol": 1e-14, "gtol": 1e-10, "maxcor": 20})
        x = res.x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        md = float(np.max((U @ U.T)[comp_mask]))
        if md < -0.5 * tau:
            break

    if lse_polish:
        for beta in [120.0, 400.0, 1200.0]:
            res = minimize(make_lse_fg(beta), x, jac=True, method="L-BFGS-B",
                           options={"maxiter": 250, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
            x = res.x
            V = x.reshape(n, k)
            U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            md = float(np.max((U @ U.T)[comp_mask]))
            if md < -0.015:
                break

    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    return float(np.max(G[comp_mask])), float(np.min(G[comp_mask])), int(np.sum(G[comp_mask] >= 0.0)) // 2, U


def solve_lse_plain(comp_mask, k, seed_V, betas=(8.0, 30.0, 120.0, 500.0), maxiter=250):
    n = comp_mask.shape[0]
    x = seed_V.ravel().copy()
    for beta in betas:
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            ed = G[comp_mask]
            m = float(np.max(ed))
            W = np.zeros_like(G)
            W[comp_mask] = np.exp(beta * (ed - m))
            Z = float(np.sum(W))
            val = m + math.log(Z) / beta
            P = W / Z
            gU = 2.0 * (P @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        res = minimize(fg, x, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
        x = res.x
    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    return float(np.max(G[comp_mask])), float(np.min(G[comp_mask])), int(np.sum(G[comp_mask] >= 0.0)) // 2, U


def main():
    _, mask2 = build_c7_pow_comp_mask(2)
    rng = np.random.default_rng(110)

    print("=== [11A] Benchmark on C_7^2 (k=10): Plain R3-LSE vs Shifted-Softplus (10 trials each!) ===")
    pass_lse = 0; best_lse = 1e9
    for tr in range(10):
        md, mind, npos, _ = solve_lse_plain(mask2, 10, rng.standard_normal((49, 10)), betas=(8.0, 30.0, 120.0, 500.0))
        if md < -1e-4: pass_lse += 1
        best_lse = min(best_lse, md)
    print(f"  Plain R3-LSE [8,30,120,500]: pass={pass_lse}/10, best_md={best_lse:+.6f}")

    pass_sp = 0; best_sp = 1e9
    for tr in range(10):
        md, mind, npos, _ = solve_shifted_softplus(
            mask2, 10, rng.standard_normal((49, 10)),
            tau_sched=[(40.0, 0.04, 300), (150.0, 0.02, 300)],
            lse_polish=True
        )
        if md < -1e-4: pass_sp += 1
        best_sp = min(best_sp, md)
    print(f"  Shifted-Softplus (tau=0.04->0.02): pass={pass_sp}/10, best_md={best_sp:+.6f}")

    # Test C_7^2 at k=9 with Shifted-Softplus too!
    best_sp9 = 1e9
    for tr in range(5):
        md, mind, npos, _ = solve_shifted_softplus(
            mask2, 9, rng.standard_normal((49, 9)),
            tau_sched=[(40.0, 0.04, 300), (150.0, 0.015, 400)],
            lse_polish=True
        )
        best_sp9 = min(best_sp9, md)
    print(f"  Shifted-Softplus C_7^2 k=9 (5 trials): best_md={best_sp9:+.6f}")

    # Now UNLEASH Shifted-Softplus on C_7^3!!
    _, mask3 = build_c7_pow_comp_mask(3)
    n = 343
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

    print(f"\n=== [11B] Shifted-Softplus Sweep on C_7^3 (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")
    # Sweep from k=48 down to k=32! Start at k=44, 40, 38, 36, 35, 34, 33, 32!
    for k in [48, 44, 40, 38, 36, 35, 34, 33, 32]:
        t0 = time.time()
        tau1 = 1.2 / k   # slightly above 1/k simplex target
        tau2 = 0.6 / k
        md, mind, npos, U = solve_shifted_softplus(
            mask3, k, rng.standard_normal((n, k)),
            tau_sched=[(60.0, tau1, 400), (200.0, tau2, 400), (600.0, 0.004, 300)],
            lse_polish=True
        )
        dt = time.time() - t0
        tag = "WORLD-FIRST C7^3 BEAT!!" if (md < 0 and k <= 35) else ("CERTIFIED!" if md < 0 else "STALLED")
        print(f"  k={k:2d} (Phi<={k+1:2d}, {(k+1)**(1/3):.5f}): margin=[{mind:+.3f}, {md:+.7f}], pos={npos:4d} [{tag}] ({dt:.2f}s)")
        if md < -1e-5 and k <= 38:
            V_int = np.round(U * 10000).astype(int)
            max_int = int(np.max((V_int @ V_int.T)[mask3]))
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
                    "n_comp_edges": int(np.sum(mask3)) // 2,
                    "vectors": U.tolist(),
                }, f)
            print(f"    *** SAVED {path}: int(x10000) max_int_dot={max_int} {'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")


if __name__ == "__main__":
    main()
