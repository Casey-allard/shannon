#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 19 (Mind 4 @integral-geometer):
DEEP RRR(beta=0.12..0.22) + LSE POLISH CASCADE FROM EXPLICIT ANALYTIC V_41:
  41 -> 40 -> 39 -> 38 -> 37 -> 36 -> 35 -> 34 -> 33!!
Target: k <= 35 (Phi_Box(C_7^3) <= 36 < 36.5173 = theta(C_7)^3)!!
Uses fast partial eigh + LSE polish whenever RRR gets max_dot < +0.04!
"""
import json
import math
import time
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import milp, LinearConstraint, Bounds, minimize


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


def build_explicit_v41():
    coords2, _ = build_c7_pow_comp_mask(2)
    n2 = 49
    A = np.zeros((n2, n2), dtype=np.float64)
    offsets = np.array([[0, 0], [0, 1], [1, 0], [1, 1]], dtype=np.int32)
    for c_idx in range(n2):
        pts = (coords2[c_idx][None, :] + offsets) % 7
        v_idxs = pts[:, 0] * 7 + pts[:, 1]
        A[v_idxs, c_idx] = 1.0
    res = milp(c=np.ones(n2), integrality=np.ones(n2),
               bounds=Bounds(np.zeros(n2), np.ones(n2)),
               constraints=LinearConstraint(A, np.ones(n2), np.full(n2, np.inf)))
    chosen = np.where(res.x > 0.5)[0].tolist()
    m = len(chosen)
    assert m == 14
    clique_of_p = np.zeros(n2, dtype=int)
    for p in range(n2):
        for ci, c_idx in enumerate(chosen):
            if A[p, c_idx] > 0.5:
                clique_of_p[p] = ci
                break
    G_s = np.full((m, m), -1.0 / (m - 1))
    np.fill_diagonal(G_s, 1.0)
    ev, evec = np.linalg.eigh(G_s)
    idx = np.argsort(ev)[::-1][:m - 1]
    S14 = evec[:, idx] * np.sqrt(ev[idx])[None, :]
    W7 = np.array([[math.cos(2.0 * math.pi * z / 7.0), math.sin(2.0 * math.pi * z / 7.0)] for z in range(7)])
    eps_c7 = -math.cos(4.0 * math.pi / 7.0)
    beta2 = eps_c7 / ((14.0 / 13.0) + eps_c7)
    alpha, beta = math.sqrt(1.0 - beta2), math.sqrt(beta2)
    V41 = np.zeros((343, 41), dtype=np.float64)
    for p in range(49):
        ci = clique_of_p[p]
        for z in range(7):
            v = p * 7 + z
            V41[v, 2 * ci : 2 * ci + 2] = alpha * W7[z]
            V41[v, 28 :] = beta * S14[ci]
    _, mask3 = build_c7_pow_comp_mask(3)
    return V41, mask3


def normalize_rows(V):
    return V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)


def proj_A_box(G, comp_mask, eps, lo):
    X = G.copy()
    X[comp_mask] = np.clip(X[comp_mask], -lo, -eps)
    X[~comp_mask] = np.clip(X[~comp_mask], -0.25, 1.0)
    np.fill_diagonal(X, 1.0)
    return X


def proj_Bk(G, k):
    n = G.shape[0]
    G_sym = 0.5 * (G + G.T)
    ev, evec = eigh(G_sym, subset_by_index=[n - k, n - 1])
    ev_pos = np.maximum(ev, 0.0)
    V = evec * np.sqrt(ev_pos)[None, :]
    return V @ V.T, V


def lse_polish(comp_mask, U_init, betas=(150.0, 450.0, 1400.0), maxiter=280):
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
        U = normalize_rows(x.reshape(n, k))
        md = float(np.max((U @ U.T)[comp_mask]))
        if md < -0.012:
            break
    U = normalize_rows(x.reshape(n, k))
    ed = (U @ U.T)[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), int(np.sum(ed >= 0.0)) // 2, U


def rrr_run(comp_mask, k, G_start, eps=0.008, lo=0.80, beta=0.15, max_iter=1000, noise=0.01, seed=42):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal(G_start.shape)
    X = G_start + noise * 0.5 * (A + A.T)
    best_md = 1e9; best_U = None; best_it = 0
    for it in range(1, max_iter + 1):
        Y = proj_A_box(X, comp_mask, eps, lo)
        Z, V = proj_Bk(2.0 * Y - X, k)
        X = X + beta * (Z - Y)
        if it % 20 == 0 or it == max_iter:
            norms = np.linalg.norm(V, axis=1, keepdims=True)
            if np.min(norms) > 1e-8:
                U = V / norms
                md = float(np.max((U @ U.T)[comp_mask]))
                if md < best_md:
                    best_md, best_U, best_it = md, U.copy(), it
                if md < -0.4 * eps:
                    return md, best_U, it
    return best_md, best_U, best_it


def main():
    V41, mask3 = build_explicit_v41()
    u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
    theta7 = 7.0 / (1.0 + 2.0 * u1)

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
                "bar_chi_f_cubed": 42.875,
                "max_edge_dot_float": float(md),
                "int_scale": 10000,
                "max_int_edge_dot": max_int,
                "n_comp_edges": int(np.sum(mask3)) // 2,
                "vectors": U.tolist(),
            }, f)
        print(f"    *** CERTIFIED & SAVED {path}: md={md:+.8f}, int(x10000) max_int={max_int} "
              f"{'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    # Save EXACT unperturbed analytic V_41 first!
    md41 = float(np.max((V41 @ V41.T)[mask3]))
    print(f"=== [19A] Exact Analytic V_41: md={md41:+.8f} (Phi_Box(C_7^3) <= 42 < 42.875 = bar_chi_f!) ===")
    save_witness(41, V41, md41)

    # Cascade 40 -> 39 -> 38 -> 37 -> 36 -> 35 -> 34 -> 33!
    print(f"\n=== [19B] Deep RRR + LSE Cascade from V_41: 40 -> ... -> 35 (theta^3 = {theta7**3:.4f}) ===")
    G_cur = V41 @ V41.T
    t_global = time.time()
    best_certified_k = 41

    for k in [40, 39, 38, 37, 36, 35, 34, 33]:
        if time.time() - t_global > 46.0:
            print(f"  [Budget reached after k={best_certified_k}]")
            break
        t0 = time.time()
        eps = 0.008 if k >= 38 else (0.005 if k >= 36 else 0.003)
        lo = 0.80 if k >= 37 else 0.85
        # Try RRR(beta=0.15, max_iter=1000) from G_cur!
        md_r, U_r, it_r = rrr_run(mask3, k, G_cur, eps=eps, lo=lo, beta=0.15, max_iter=1000, noise=0.012, seed=100 + k)
        # Immediately LSE polish if RRR got close (< +0.03) or already negative!
        if U_r is not None and md_r < 0.03:
            md_p, mind_p, npos_p, U_p = lse_polish(mask3, U_r, betas=(150.0, 500.0, 1500.0), maxiter=300)
            if md_p < md_r:
                md_r, U_r = md_p, U_p
        # If still not negative, try beta=0.22 with fresh noise!
        if md_r >= -1e-5 and (time.time() - t_global) < 42.0:
            md_r2, U_r2, it_r2 = rrr_run(mask3, k, G_cur, eps=eps * 0.7, lo=0.85, beta=0.22, max_iter=1000, noise=0.025, seed=200 + k)
            if U_r2 is not None and md_r2 < 0.03:
                md_p2, _, _, U_p2 = lse_polish(mask3, U_r2, betas=(150.0, 500.0, 1500.0), maxiter=300)
                if md_p2 < md_r2:
                    md_r2, U_r2 = md_p2, U_p2
            if md_r2 < md_r:
                md_r, U_r, it_r = md_r2, U_r2, it_r2

        ed = (U_r @ U_r.T)[mask3]
        mind_f = float(np.min(ed))
        npos_f = int(np.sum(ed >= 0.0)) // 2
        dt = time.time() - t0
        tag = "WORLD-FIRST C7^3 BEAT!!" if (md_r < 0 and k <= 35) else ("CERTIFIED < chi_f^3!!" if md_r < 0 else "STALLED")
        print(f"  k={k:2d} (Phi_Box<={k+1:2d}, {(k+1)**(1/3):.5f}): "
              f"margin=[{mind_f:+.3f}, {md_r:+.7f}], pos={npos_f:4d} (it={it_r:4d}, {dt:.2f}s) [{tag}]")
        if md_r < -1e-5:
            best_certified_k = k
            G_cur = U_r @ U_r.T
            save_witness(k, U_r, md_r)
        else:
            # Keep trying k=35 directly even if k=36 stalled, OR update G_cur? Stop only if two consecutive fail!
            if k <= best_certified_k - 2:
                break


if __name__ == "__main__":
    main()
