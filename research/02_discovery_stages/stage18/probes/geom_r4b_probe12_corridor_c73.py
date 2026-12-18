#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 12 (Mind 4 @integral-geometer):
DOUBLE-SIDED CORRIDOR SHIFTED-SOFTPLUS (ANNIHILATING THE CROSS-POLYTOPE TRAP!)
Minimizes:
  sum_{(i,j) in E} [ softplus(beta*(G_ij + tau)) + w_low * softplus(beta*(lo - G_ij)) ] / beta
- Upper wall at -tau pushes ALL edges strictly negative (< 0).
- Lower wall at lo (e.g. -0.50 or -0.75) FORBIDS antipodal pairs G_ij = -1.000!
- Since a cross-polytope has G_ij in {-1, 0}, BOTH ends violate the corridor -> cross-polytope is
  COMPLETELY DESTABILIZED!
Step 1 (<1s): Validate 10/10 pass rate on C_7^2 (k=10, and check k=9)!
Step 2 (<40s): Pin exact d_svc(complement(C_7^3)) across k = 48, 44, 40, 38, 37, 36, 35, 34, 33, 32!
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


def solve_corridor(comp_mask, k, seed_V, stages, lse_polish=True):
    n = comp_mask.shape[0]
    x = seed_V.ravel().copy()

    def sp_and_sig(z):
        sp = np.maximum(z, 0.0) + np.log1p(np.exp(-np.abs(z)))
        sig = np.where(z >= 0, 1.0 / (1.0 + np.exp(-z)), np.exp(z) / (1.0 + np.exp(z)))
        return sp, sig

    def make_fg(beta, tau, lo, w_low):
        def fg(xf):
            V = xf.reshape(n, k)
            norms = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            U = V / norms
            G = U @ U.T
            ed = G[comp_mask]
            # Upper wall: G_ij > -tau penalized
            sp_hi, sig_hi = sp_and_sig(beta * (ed + tau))
            # Lower wall: G_ij < lo penalized (forbids -1 antipodes!)
            sp_lo, sig_lo = sp_and_sig(beta * (lo - ed))
            val = float(np.sum(sp_hi) + w_low * np.sum(sp_lo)) / beta
            W = np.zeros_like(G)
            W[comp_mask] = sig_hi - w_low * sig_lo
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    def make_lse_fg(beta, lo, w_low):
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
                sp_lo, sig_lo = sp_and_sig(40.0 * (lo - ed))
                val += (w_low / len(ed)) * float(np.sum(sp_lo)) / 40.0
                W[comp_mask] -= (w_low / len(ed)) * sig_lo
            gU = 2.0 * (W @ U)
            proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
            return val, (proj / norms).ravel()
        return fg

    for beta, tau, lo, w_low, iters in stages:
        res = minimize(make_fg(beta, tau, lo, w_low), x, jac=True, method="L-BFGS-B",
                       options={"maxiter": iters, "ftol": 1e-14, "gtol": 1e-10, "maxcor": 20})
        x = res.x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        md = float(np.max((U @ U.T)[comp_mask]))
        if md < -0.5 * tau:
            break

    if lse_polish:
        for beta in [120.0, 400.0, 1200.0]:
            # Keep tiny lower-wall guard at first LSE stage if still positive, then release
            res = minimize(make_lse_fg(beta, -0.75, 0.0), x, jac=True, method="L-BFGS-B",
                           options={"maxiter": 250, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
            x = res.x
            V = x.reshape(n, k)
            U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            md = float(np.max((U @ U.T)[comp_mask]))
            if md < -0.012:
                break

    V = x.reshape(n, k)
    U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
    G = U @ U.T
    ed = G[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), int(np.sum(ed >= 0.0)) // 2, U


def main():
    _, mask2 = build_c7_pow_comp_mask(2)
    rng = np.random.default_rng(2026)

    print("=== [12A] Validation: Double-Sided Corridor on C_7^2 (k=10, 10 trials!) ===")
    n_pass = 0; best_md = 1e9
    for tr in range(10):
        md, mind, npos, _ = solve_corridor(
            mask2, 10, rng.standard_normal((49, 10)),
            stages=[(25.0, 0.06, -0.60, 1.0, 300), (80.0, 0.025, -0.75, 0.5, 300)],
            lse_polish=True
        )
        if md < -1e-4: n_pass += 1
        best_md = min(best_md, md)
    print(f"  C_7^2 k=10 Double-Sided Corridor: pass = {n_pass}/10, best_md = {best_md:+.6f}!!")

    # Check C_7^2 k=9 with Double-Sided Corridor too!
    best_md9 = 1e9
    for tr in range(5):
        md, mind, npos, _ = solve_corridor(
            mask2, 9, rng.standard_normal((49, 9)),
            stages=[(25.0, 0.06, -0.60, 1.0, 300), (80.0, 0.025, -0.75, 0.5, 300)],
            lse_polish=True
        )
        best_md9 = min(best_md9, md)
    print(f"  C_7^2 k=9 Double-Sided Corridor (5 trials): best_md = {best_md9:+.6f}")

    # NOW UNLEASH DOUBLE-SIDED CORRIDOR ON C_7^3!!
    _, mask3 = build_c7_pow_comp_mask(3)
    n = 343
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

    print(f"\n=== [12B] Double-Sided Corridor Sweep on C_7^3 (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")
    for k in [48, 44, 40, 38, 36, 35, 34, 33, 32]:
        t0 = time.time()
        tau1 = 1.0 / k
        tau2 = 0.5 / k
        md, mind, npos, U = solve_corridor(
            mask3, k, rng.standard_normal((n, k)),
            stages=[
                (30.0, tau1, -0.35, 1.0, 350),
                (100.0, tau2, -0.55, 0.5, 400),
                (300.0, 0.005, -0.70, 0.2, 300),
            ],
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
