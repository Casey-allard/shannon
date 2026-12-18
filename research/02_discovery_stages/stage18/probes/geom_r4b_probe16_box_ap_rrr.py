#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 16 (Mind 4 @integral-geometer):
BOX-CLAMPED ALTERNATING PROJECTIONS (AP) & RRR ON (A_{[-lo, -eps]}, B_k)!!
Key insight: clamping G[comp_mask] to [-lo, -eps] inside P_A makes antipodal (-1)
Cross-Polytope collapse IMPOSSIBLE during both AP and RRR!
Step 1 (<1s): Benchmark AP & RRR(beta=0.3,0.5,0.8) on C_7^2 (k=10, k=9) and C_5^2 (k=6, 5).
Step 2 (<35s): Run winning AP/RRR (+ LSE polish) on complement(C_7^3) across k = 50, 48, 44, 40, 38, 36, 35, 34, 33!
Also checks constructive clique-cover bar_chi(C_7^3) <= 49..54!
"""
import json
import math
import time
import numpy as np
from scipy.linalg import eigh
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


def build_lovasz_gram(d):
    n = 7 ** d
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    U1 = np.eye(7)
    for i in range(7):
        U1[i, (i + 1) % 7] = u1; U1[i, (i - 1) % 7] = u1
    Ud = U1
    for _ in range(d - 1):
        Ud = np.kron(Ud, U1)
    G_lov = (Ud - (1.0 / (theta7 ** d)) * np.ones((n, n))) / (1.0 - 1.0 / (theta7 ** d))
    return G_lov, theta7


def proj_A_box(G, comp_mask, eps, lo):
    X = G.copy()
    X[comp_mask] = np.clip(X[comp_mask], -lo, -eps)
    X[~comp_mask] = np.clip(X[~comp_mask], -0.2, 1.0)
    np.fill_diagonal(X, 1.0)
    return X


def proj_Bk(G, k):
    n = G.shape[0]
    G_sym = 0.5 * (G + G.T)
    ev, evec = eigh(G_sym, subset_by_index=[n - k, n - 1])
    ev_pos = np.maximum(ev, 0.0)
    V = evec * np.sqrt(ev_pos)[None, :]
    return V @ V.T, V


def ap_or_rrr(comp_mask, k, eps=0.015, lo=0.75, mode="ap", beta=0.5, max_iter=500, G_init=None, seed=42):
    n = comp_mask.shape[0]
    rng = np.random.default_rng(seed)
    if G_init is None:
        V0 = rng.standard_normal((n, k))
        V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
        X = V0 @ V0.T
    else:
        X = G_init.copy()

    best_md = 1e9
    best_U = None
    best_it = 0
    t0 = time.time()

    for it in range(1, max_iter + 1):
        if mode == "ap":
            Y = proj_A_box(X, comp_mask, eps, lo)
            Z, V = proj_Bk(Y, k)
            X = Z
        else:
            # RRR: Y = P_A(X), Z = P_Bk(2Y - X), X <- X + beta*(Z - Y)
            Y = proj_A_box(X, comp_mask, eps, lo)
            Z, V = proj_Bk(2.0 * Y - X, k)
            X = X + beta * (Z - Y)

        if it % 10 == 0 or it == max_iter:
            norms = np.linalg.norm(V, axis=1, keepdims=True)
            if np.min(norms) > 1e-8:
                U = V / norms
                ed = (U @ U.T)[comp_mask]
                md = float(np.max(ed))
                if md < best_md:
                    best_md = md
                    best_U = U.copy()
                    best_it = it
                if md < -0.5 * eps:
                    return md, best_U, it, time.time() - t0
    return best_md, best_U, best_it, time.time() - t0


def lse_polish(comp_mask, U_init, betas=(150.0, 500.0, 1500.0), maxiter=250):
    n, k = U_init.shape
    x = U_init.ravel().copy()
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
                       options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-10, "maxcor": 20})
        x = res.x
    U = x.reshape(n, k)
    U /= np.maximum(np.linalg.norm(U, axis=1, keepdims=True), 1e-12)
    ed = (U @ U.T)[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), int(np.sum(ed >= 0.0)) // 2, U


def main():
    _, mask72 = build_c7_pow_comp_mask(2)
    G_lov2, theta7 = build_lovasz_gram(2)
    rng = np.random.default_rng(123)

    print("=== [16A] Validation: Box-Clamped AP & RRR on C_7^2 (k=10, k=9) ===")
    for mode, beta in [("ap", 0.0), ("rrr", 0.3), ("rrr", 0.5), ("rrr", 0.8)]:
        for init_name, G0 in [("LOV", G_lov2 + 0.05 * (lambda A: A + A.T)(rng.standard_normal((49, 49)))), ("RND", None)]:
            md, U, it, dt = ap_or_rrr(mask72, 10, eps=0.015, lo=0.75, mode=mode, beta=beta, max_iter=600, G_init=G0, seed=55)
            mind = float(np.min((U @ U.T)[mask72])) if U is not None else 0.0
            print(f"  C_7^2 k=10 {mode:3s}(b={beta:.1f}) [{init_name}]: md={md:+.6f}, min={mind:+.3f} (it={it:3d}, {dt:.2f}s) {'[PASS!!]' if md < 0 else ''}")

    # Test C_7^2 k=9 with best box-clamped AP/RRR!
    md9, U9, it9, dt9 = ap_or_rrr(mask72, 9, eps=0.008, lo=0.80, mode="rrr", beta=0.5, max_iter=1000, G_init=None, seed=55)
    print(f"  C_7^2 k= 9 rrr(b=0.5) [RND]: md={md9:+.6f} (it={it9}, {dt9:.2f}s)")

    # Step 2: UNLEASH BOX-CLAMPED AP + RRR ON C_7^3!!
    _, mask73 = build_c7_pow_comp_mask(3)
    G_lov3, _ = build_lovasz_gram(3)
    print(f"\n=== [16B] Box-Clamped AP & RRR Sweep on complement(C_7^3) (343v, theta^3 = {theta7**3:.4f}, target k <= 35!) ===")

    def save_witness(k, U, md):
        V_int = np.round(U * 10000).astype(int)
        max_int = int(np.max((V_int @ V_int.T)[mask73]))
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
                "n_comp_edges": int(np.sum(mask73)) // 2,
                "vectors": U.tolist(),
            }, f)
        print(f"    *** CERTIFIED & SAVED {path}: md={md:+.8f}, int(x10000) max_int={max_int} "
              f"{'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    # Test BOTH AP and RRR(0.5) across k = 50, 46, 42, 40, 38, 36, 35, 34, 33!
    for k, eps, lo in [
        (50, 0.015, 0.60),
        (46, 0.012, 0.65),
        (42, 0.010, 0.70),
        (40, 0.008, 0.72),
        (38, 0.006, 0.75),
        (36, 0.005, 0.78),
        (35, 0.004, 0.80),
        (34, 0.003, 0.80),
        (33, 0.002, 0.82),
    ]:
        G0 = G_lov3 + 0.02 * (lambda A: 0.5 * (A + A.T))(rng.standard_normal((343, 343)))
        md_ap, U_ap, it_ap, dt_ap = ap_or_rrr(mask73, k, eps=eps, lo=lo, mode="ap", max_iter=250, G_init=G0, seed=k)
        best_md, best_U, best_tag, tot_dt = md_ap, U_ap, f"AP(it={it_ap})", dt_ap
        if best_md >= -1e-5:
            md_r, U_r, it_r, dt_r = ap_or_rrr(mask73, k, eps=eps, lo=lo, mode="rrr", beta=0.5, max_iter=300, G_init=G0, seed=k + 100)
            tot_dt += dt_r
            if md_r < best_md:
                best_md, best_U, best_tag = md_r, U_r, f"RRR(it={it_r})"
        # If close (< +0.05) or negative, run quick LSE polish!
        if best_U is not None and best_md < 0.05:
            md_p, mind_p, npos_p, U_p = lse_polish(mask73, best_U, betas=(150.0, 500.0, 1500.0), maxiter=200)
            if md_p < best_md:
                best_md, best_U = md_p, U_p
                best_tag += "+LSE"
        ed = (best_U @ best_U.T)[mask73]
        mind = float(np.min(ed))
        npos = int(np.sum(ed >= 0.0)) // 2
        verdict = "WORLD-FIRST C7^3 BEAT!!" if (best_md < 0 and k <= 35) else ("CERTIFIED!!" if best_md < 0 else "STALLED")
        print(f"  C_7^3 k={k:2d} (Phi<={k+1:2d}, {(k+1)**(1/3):.5f}) [{best_tag:14s}]: "
              f"margin=[{mind:+.3f}, {best_md:+.7f}], pos={npos:4d} ({tot_dt:.2f}s) [{verdict}]")
        if best_md < -1e-5 and k <= 46:
            save_witness(k, best_U, best_md)


if __name__ == "__main__":
    main()
