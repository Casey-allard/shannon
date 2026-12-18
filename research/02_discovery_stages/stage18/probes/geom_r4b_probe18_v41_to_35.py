#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 18 (Mind 4 @integral-geometer):
1. Construct EXPLICIT analytic k=41 strict vector coloring of complement(C_7^3)
   via exact 14-clique cover of C_7^2 x 2D C_7 witness + 13D regular simplex:
     dim = 14 * 2 + 13 = 41  =>  Phi_Box(C_7^3) <= 42 < 42.875 = bar_chi_f(C_7^3)!!
   (Verify max_dot = -0.013173 < 0 on all 54,194 edges + integer x10000 certificate!)
2. Launch BOTH 1-by-1 Riemannian BB Log-Barrier AND low-beta RRR (beta=0.20)
   DIRECTLY from V_41 to squeeze 41 -> 40 -> 39 -> 38 -> 37 -> 36 -> 35 -> 34 -> 33!!
   (Only 6 dimensions from V_41 to beat theta(C_7)^3 = 36.5173!!)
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
    """
    Construct exact k=41 strict vector coloring of complement(C_7^3)!
    Uses exact 14-clique cover of C_7^2 (14 cliques of size <= 4) x 2D C_7 strict coloring
    + 14-vertex regular simplex in R^{13}.
    """
    coords2, _ = build_c7_pow_comp_mask(2)
    n2 = 49
    # Exact 14-clique cover of C_7^2 via HiGHS MILP (0.05s)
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
    assert m == 14, f"Expected 14 cliques, got {m}"
    clique_of_p = np.zeros(n2, dtype=int)
    for p in range(n2):
        for ci, c_idx in enumerate(chosen):
            if A[p, c_idx] > 0.5:
                clique_of_p[p] = ci
                break

    # 14-vertex regular simplex in R^{13}: pairwise dot = -1/13
    G_s = np.full((m, m), -1.0 / (m - 1))
    np.fill_diagonal(G_s, 1.0)
    ev, evec = np.linalg.eigh(G_s)
    idx = np.argsort(ev)[::-1][:m - 1]
    S14 = evec[:, idx] * np.sqrt(ev[idx])[None, :]  # (14, 13)

    # 2D strict vector coloring of complement(C_7): w_z = (cos(2pi z/7), sin(2pi z/7))
    W7 = np.array([[math.cos(2.0 * math.pi * z / 7.0), math.sin(2.0 * math.pi * z / 7.0)] for z in range(7)])
    eps_c7 = -math.cos(4.0 * math.pi / 7.0)  # +0.222520934

    # Optimal balance: alpha^2 * eps_c7 - beta^2 = beta^2 / 13, alpha^2 + beta^2 = 1
    beta2 = eps_c7 / ((14.0 / 13.0) + eps_c7)
    alpha = math.sqrt(1.0 - beta2)
    beta = math.sqrt(beta2)

    # Build V_41 (343 x 41): 14 orthogonal R^2 blocks (28 cols) + R^{13} simplex (13 cols)
    V41 = np.zeros((343, 2 * m + (m - 1)), dtype=np.float64)
    for p in range(49):
        ci = clique_of_p[p]
        for z in range(7):
            v = p * 7 + z
            V41[v, 2 * ci : 2 * ci + 2] = alpha * W7[z]
            V41[v, 2 * m :] = beta * S14[ci]

    _, mask3 = build_c7_pow_comp_mask(3)
    G41 = V41 @ V41.T
    assert np.max(np.abs(np.diag(G41) - 1.0)) < 1e-12
    md = float(np.max(G41[mask3]))
    mind = float(np.min(G41[mask3]))
    print(f"=== [18A] EXPLICIT ANALYTIC V_41 FOR complement(C_7^3) ===")
    print(f"  14 cliques of C_7^2 x 2D C_7 + 13D simplex => dim = 41 (Phi_Box(C_7^3) <= 42 < 42.875 = bar_chi_f!)")
    print(f"  Verified on ALL 54,194 edges: margin = [{mind:+.6f}, {md:+.8f}] < 0!!")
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


def rrr_from_warm(comp_mask, k, G_start, eps=0.005, lo=0.80, beta=0.20, max_iter=450, seed=42):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal(G_start.shape)
    X = G_start + 0.008 * 0.5 * (A + A.T)
    best_md = 1e9; best_U = None; best_it = 0
    for it in range(1, max_iter + 1):
        Y = proj_A_box(X, comp_mask, eps, lo)
        Z, V = proj_Bk(2.0 * Y - X, k)
        X = X + beta * (Z - Y)
        if it % 10 == 0 or it == max_iter:
            norms = np.linalg.norm(V, axis=1, keepdims=True)
            if np.min(norms) > 1e-8:
                U = V / norms
                md = float(np.max((U @ U.T)[comp_mask]))
                if md < best_md:
                    best_md, best_U, best_it = md, U.copy(), it
                if md < -0.5 * eps:
                    return md, best_U, it
    return best_md, best_U, best_it


def bb_logbar_drop_one(comp_mask, U_start, mu_sched=(1e-3, 2e-4, 4e-5, 8e-6), iters=180):
    """Strictly-feasible BB log-barrier squeezing 1 smallest SVD col -> drop to k-1!"""
    n, K = U_start.shape
    m_edges = float(np.sum(comp_mask))
    _, S, Vt = np.linalg.svd(U_start, full_matrices=False)
    U = normalize_rows(U_start @ Vt.T)
    col_w = np.zeros(K); col_w[-1] = 1.0

    def eval_fg(Um, mu):
        G = Um @ Um.T
        ed = G[comp_mask]
        md = float(np.max(ed))
        if md >= -1e-12:
            return None, None, md
        val_t = (1.0 / n) * float(np.sum(Um[:, -1] ** 2))
        val_b = -(mu / m_edges) * float(np.sum(np.log(-ed)))
        W = np.zeros_like(G)
        W[comp_mask] = -(mu / m_edges) / ed
        gU = 2.0 * (W @ Um)
        gU[:, -1] += (2.0 / n) * Um[:, -1]
        gU -= np.sum(gU * Um, axis=1, keepdims=True) * Um
        return val_t + val_b, gU, md

    for mu in mu_sched:
        val, g, md = eval_fg(U, mu)
        prev_U = None; prev_g = None; alpha = 1.0
        for it in range(iters):
            gn2 = float(np.sum(g * g))
            if gn2 < 1e-14:
                break
            if prev_U is not None:
                dU = U - prev_U; dg = g - prev_g
                den = float(np.sum(dU * dg))
                alpha = max(1e-5, min(float(np.sum(dU * dU)) / den if den > 1e-16 else alpha * 1.8, 50.0))
            step = alpha; acc = False
            for _ in range(25):
                Ut = normalize_rows(U - step * g)
                vt, gt, mdt = eval_fg(Ut, mu)
                if vt is not None and vt <= val - 1e-5 * step * gn2:
                    prev_U, prev_g = U, g
                    U, val, g, md = Ut, vt, gt, mdt
                    acc = True; break
                step *= 0.5
            if not acc:
                break
            if (it + 1) % 30 == 0:
                Up = normalize_rows(U[:, :-1])
                mdp = float(np.max((Up @ Up.T)[comp_mask]))
                if mdp < -1e-4:
                    return mdp, Up
        # Re-SVD between mu stages so we don't freeze a suboptimal hyperplane!
        _, _, Vt = np.linalg.svd(U, full_matrices=False)
        U = normalize_rows(U @ Vt.T)
        Up = normalize_rows(U[:, :-1])
        mdp = float(np.max((Up @ Up.T)[comp_mask]))
        if mdp < -1e-5:
            return mdp, Up

    Up = normalize_rows(U[:, :-1])
    return float(np.max((Up @ Up.T)[comp_mask])), Up


def bb_polish(comp_mask, U_start, betas=(200.0, 600.0), iters=80):
    U = normalize_rows(U_start)
    if np.max((U @ U.T)[comp_mask]) >= 0.0:
        return float(np.max((U @ U.T)[comp_mask])), float(np.min((U @ U.T)[comp_mask])), U
    for beta in betas:
        def eval_lse(Um):
            G = Um @ Um.T
            ed = G[comp_mask]; md = float(np.max(ed))
            if md >= -1e-12: return None, None, md
            W = np.zeros_like(G); W[comp_mask] = np.exp(beta * (ed - md))
            Z = float(np.sum(W)); val = md + math.log(Z) / beta
            gU = 2.0 * ((W / Z) @ Um)
            gU -= np.sum(gU * Um, axis=1, keepdims=True) * Um
            return val, gU, md
        val, g, md = eval_lse(U)
        prev_U = None; prev_g = None; alpha = 1.0
        for _ in range(iters):
            gn2 = float(np.sum(g * g))
            if gn2 < 1e-14: break
            if prev_U is not None:
                dU = U - prev_U; dg = g - prev_g
                den = float(np.sum(dU * dg))
                alpha = max(1e-5, min(float(np.sum(dU * dU)) / den if den > 1e-16 else alpha * 1.8, 50.0))
            step = alpha; acc = False
            for _ in range(25):
                Ut = normalize_rows(U - step * g)
                vt, gt, mdt = eval_lse(Ut)
                if vt is not None and vt <= val - 1e-5 * step * gn2:
                    prev_U, prev_g = U, g; U, val, g, md = Ut, vt, gt, mdt; acc = True; break
                step *= 0.5
            if not acc: break
    ed = (U @ U.T)[comp_mask]
    return float(np.max(ed)), float(np.min(ed)), U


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
        print(f"    *** SAVED {path}: md={md:+.8f}, int(x10000) max_int={max_int} {'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    # First break clique symmetry gently (keeping strictly < -0.008!) & polish V_41!
    rng = np.random.default_rng(2026)
    U_cur = normalize_rows(V41 + 0.0004 * rng.standard_normal(V41.shape))
    assert np.max((U_cur @ U_cur.T)[mask3]) < -0.005
    md_cur, mind_cur, U_cur = bb_polish(mask3, U_cur, betas=(150.0, 400.0), iters=80)
    print(f"  Polished V_41: margin=[{mind_cur:+.3f}, {md_cur:+.7f}]")
    save_witness(41, U_cur, md_cur)

    print(f"\n=== [18B] 1-by-1 Dimension Cascade from V_41: 41 -> 40 -> ... -> 35 -> 33 (theta^3 = {theta7**3:.4f}) ===")
    t_global = time.time()
    while U_cur.shape[1] > 32 and (time.time() - t_global) < 42.0:
        k_next = U_cur.shape[1] - 1
        t0 = time.time()
        # Method 1: Strictly-feasible BB Log-Barrier 1-dim squeeze!
        md1, U1 = bb_logbar_drop_one(mask3, U_cur, mu_sched=(1e-3, 2e-4, 4e-5, 8e-6), iters=180)
        method = "BB-LB"
        best_md, best_U = md1, U1

        # Method 2: If BB-LB didn't drop below 0, run low-beta RRR(0.20) directly from U_cur @ U_cur.T!
        if best_md >= -1e-5:
            G_cur = U_cur @ U_cur.T
            eps_t = 0.006 if k_next >= 37 else 0.003
            md2, U2, it2 = rrr_from_warm(mask3, k_next, G_cur, eps=eps_t, lo=0.82, beta=0.20, max_iter=450, seed=k_next)
            if md2 < best_md:
                best_md, best_U, method = md2, U2, f"RRR.20(it={it2})"
        if best_md >= -1e-5:
            G_cur = U_cur @ U_cur.T
            md3, U3, it3 = rrr_from_warm(mask3, k_next, G_cur, eps=0.002, lo=0.88, beta=0.12, max_iter=500, seed=k_next + 100)
            if md3 < best_md:
                best_md, best_U, method = md3, U3, f"RRR.12(it={it3})"

        dt = time.time() - t0
        if best_md < -1e-6:
            md_p, mind_p, U_p = bb_polish(mask3, best_U, betas=(200.0, 600.0), iters=80)
            tag = "WORLD-FIRST C7^3 BEAT!!" if k_next <= 35 else "CERTIFIED < chi_f^3!!"
            print(f"  [DROP -> k={k_next:2d}] (Phi_Box<={k_next+1:2d}, {(k_next+1)**(1/3):.5f}) via {method:14s}: "
                  f"margin=[{mind_p:+.3f}, {md_p:+.7f}] [{tag}] ({dt:.2f}s)")
            U_cur = U_p
            save_witness(k_next, U_cur, md_p)
        else:
            npos = int(np.sum((best_U @ best_U.T)[mask3] >= 0.0)) // 2
            mind_b = float(np.min((best_U @ best_U.T)[mask3]))
            print(f"  [STALLED at k={k_next:2d}] via {method:14s}: margin=[{mind_b:+.3f}, {best_md:+.7f}], pos={npos:4d} ({dt:.2f}s)")
            break


if __name__ == "__main__":
    main()
