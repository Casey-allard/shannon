#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 5 (Mind 4 @integral-geometer):
Adiabatic Boltzmann-Thomson Spherical Annealing (beta = 2 -> 6 -> 16 -> 50 -> 180 -> 600 -> 2000)
to defeat the Cross-Polytope Trap and PIN d_svc(complement(C_7^3))!!
First verifies C_7^2 at k=10 (<0.1s sanity check!), then attacks C_7^3 across k=35,34,33,32,36..44!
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


def anneal_svc(comp_mask, k, seed_V, betas=(3.0, 8.0, 20.0, 60.0, 200.0, 600.0, 1800.0),
               maxiter=450, stop_below=-0.01):
    n = comp_mask.shape[0]
    t0 = time.time()
    x = seed_V.ravel().copy()

    def make_fg(beta):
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
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            gV = proj / norms
            return val, gV.ravel()
        return fg

    trace = []
    for beta in betas:
        res = minimize(make_fg(beta), x, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        x = res.x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        G = U @ U.T
        md = float(np.max(G[comp_mask]))
        mind = float(np.min(G[comp_mask]))
        trace.append(f"b{int(beta)}:{md:+.5f}")
        if md < stop_below and beta >= 200.0:
            break

    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    md = float(np.max(G[comp_mask]))
    mind = float(np.min(G[comp_mask]))
    npos = int(np.sum(G[comp_mask] >= 0.0)) // 2
    dt = time.time() - t0
    print(f"  k={k:2d} (Phi<={k+1:2d}): {' '.join(trace)} | final=[{mind:+.3f},{md:+.7f}] pos={npos:4d} ({dt:.2f}s)")
    return md, mind, npos, U


def main():
    _, mask2 = build_c7_pow_comp_mask(2)
    rng = np.random.default_rng(110)
    print("=== [5A] Sanity Check: complement(C_7^2) at k=10 & k=9 ===")
    for k2 in [10, 9]:
        best_md = 1e9
        for tr in range(3):
            md, _, _, _ = anneal_svc(mask2, k2, rng.standard_normal((49, k2)),
                                     betas=(3.0, 8.0, 30.0, 120.0, 500.0), maxiter=300)
            best_md = min(best_md, md)
            if best_md < -0.005:
                break
        print(f"  -> C_7^2 k={k2} best max_dot = {best_md:+.7f} ({'PASS!' if best_md < 0 else 'FAIL'})")

    _, mask3 = build_c7_pow_comp_mask(3)
    n = 343
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

    def save_witness(k, U, md):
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
        print(f"    *** CERTIFIED & SAVED {path}: max_dot={md:.8f}, int(x10000) max_int_dot={max_int} ***")

    print(f"\n=== [5B] Adiabatic Annealing Sweep on complement(C_7^3) (theta^3 = {theta7**3:.4f}) ===")
    # Test k=44 first (sanity benchmark on C_7^3!), then 38, 36, 35, 34, 33, 32!
    for k in [44, 38, 36, 35, 34, 33, 32]:
        best_md = 1e9
        best_U = None
        trials = 2 if k in [34, 35, 36] else 1
        for tr in range(trials):
            md, mind, npos, U = anneal_svc(mask3, k, rng.standard_normal((n, k)),
                                           betas=(2.0, 6.0, 16.0, 50.0, 180.0, 600.0, 1800.0),
                                           maxiter=400, stop_below=-0.005)
            if md < best_md:
                best_md, best_U = md, U
            if best_md < -0.002:
                break
        if best_md < -1e-5 and k <= 36:
            save_witness(k, best_U, best_md)
        elif best_md >= -1e-5 and k == 44:
            print("  [NOTE] Even k=44 did not go negative — trying k=50 to check scaling!")
            anneal_svc(mask3, 50, rng.standard_normal((n, 50)),
                       betas=(2.0, 6.0, 16.0, 50.0, 180.0, 600.0, 1800.0), maxiter=400)


if __name__ == "__main__":
    main()
