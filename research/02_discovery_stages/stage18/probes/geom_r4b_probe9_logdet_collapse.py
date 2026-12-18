#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 9 (Mind 4 @integral-geometer):
O(k)-EQUIVARIANT RIEMANNIAN LOG-DET / LOG-BARRIER RANK COLLAPSE!!
Minimizes:
  F(U) = log det((1/n) U^T U + eps I_k)  -  (mu / m_edges) sum_{(i,j) in E} log(-U_i . U_j)
strictly inside the feasible interior {max_E U_i . U_j < 0} via Riemannian BB backtracking!
- 100% O(k)-rotation-invariant (never freezes a bad hyperplane!)
- Mathematically immune to the Cross-Polytope Trap (log-barrier -> +inf at dot=0!)
- Automatically drives ALL redundant singular values of U continuously to zero!
Step 1 (<1s): Validate on C_7^2 (Lovasz rank 24 -> 10 -> 9!)
Step 2 (<45s): Unleash on C_7^3 (Lovasz rank 124 -> target k <= 35 => Phi_Box <= 36 < 36.5173!)
"""
import json
import math
import time
import numpy as np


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
    G_lov = (Ud - (1.0 / (theta7 ** d)) * np.ones((n, n))) / (1.0 - 1.0 / (theta7 ** d))
    ev, evec = np.linalg.eigh(G_lov)
    idx = np.argsort(ev)[::-1]
    ev, evec = ev[idx], evec[:, idx]
    r = int(np.sum(ev > 1e-9))
    V_lov = evec[:, :r] * np.sqrt(ev[:r])[None, :]
    return V_lov, theta7


def normalize_rows(V):
    return V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)


def bb_maximize_margin(comp_mask, U_start, betas=(200.0, 600.0), iters=80):
    U = normalize_rows(U_start)
    if np.max((U @ U.T)[comp_mask]) >= 0.0:
        return float(np.max((U @ U.T)[comp_mask])), float(np.min((U @ U.T)[comp_mask])), U

    def eval_lse(U_mat, beta):
        G = U_mat @ U_mat.T
        ed = G[comp_mask]
        md = float(np.max(ed))
        if md >= -1e-12:
            return None, None, md
        W = np.zeros_like(G)
        W[comp_mask] = np.exp(beta * (ed - md))
        Z = float(np.sum(W))
        val = md + math.log(Z) / beta
        P = W / Z
        gU = 2.0 * (P @ U_mat)
        gU = gU - np.sum(gU * U_mat, axis=1, keepdims=True) * U_mat
        return val, gU, md

    for beta in betas:
        val, g, md = eval_lse(U, beta)
        prev_U = None; prev_g = None; alpha = 1.0
        for _ in range(iters):
            gn2 = float(np.sum(g * g))
            if gn2 < 1e-14:
                break
            if prev_U is not None:
                dU = U - prev_U; dg = g - prev_g
                den = float(np.sum(dU * dg))
                alpha = max(1e-5, min(float(np.sum(dU * dU)) / den if den > 1e-16 else alpha * 2.0, 50.0))
            step = alpha
            acc = False
            for _ in range(25):
                Ut = normalize_rows(U - step * g)
                vt, gt, mdt = eval_lse(Ut, beta)
                if vt is not None and vt <= val - 1e-5 * step * gn2:
                    prev_U, prev_g = U, g
                    U, val, g, md = Ut, vt, gt, mdt
                    acc = True
                    break
                step *= 0.5
            if not acc:
                break
    G = U @ U.T
    return float(np.max(G[comp_mask])), float(np.min(G[comp_mask])), U


def logdet_rank_collapse(comp_mask, U_start, d, theta7, save_le=0,
                         eps_mu_sched=None, total_budget_sec=40.0):
    """
    Continuous O(k)-equivariant Log-Det + Log-Barrier rank collapse!
    Whenever dropping the smallest singular value(s) of U stays strictly feasible (max_dot < -1e-5),
    immediately drops them, polishes margin, and continues collapsing!
    """
    n = comp_mask.shape[0]
    m_edges = float(np.sum(comp_mask))
    U = normalize_rows(U_start)
    t_global = time.time()

    if eps_mu_sched is None:
        eps_mu_sched = [
            (2e-2, 5e-2, 250),
            (5e-3, 1.5e-2, 300),
            (1e-3, 5e-3, 350),
            (2e-4, 1.5e-3, 400),
            (5e-5, 4e-4, 400),
            (1e-5, 1e-4, 400),
        ]

    def try_drop_dims(U_mat):
        """Check largest number of trailing singular values that can be dropped while staying max_dot < -1e-5."""
        _, S, Vt = np.linalg.svd(U_mat, full_matrices=False)
        U_rot = U_mat @ Vt.T
        K = U_rot.shape[1]
        # Binary/linear scan from smallest feasible rank!
        best_k = K
        best_U = U_mat
        best_md = float(np.max((U_mat @ U_mat.T)[comp_mask]))
        # Try dropping 1, 2, 4, ... or scan downwards while feasible
        k_try = K - 1
        while k_try >= 2:
            Up = normalize_rows(U_rot[:, :k_try])
            md_p = float(np.max((Up @ Up.T)[comp_mask]))
            if md_p < -1e-5:
                best_k = k_try
                best_U = Up
                best_md = md_p
                k_try -= 1
            else:
                break
        return best_k, best_U, best_md, S

    def save_if_good(k, U_mat, md):
        if save_le > 0 and k <= save_le:
            V_int = np.round(U_mat * 10000).astype(int)
            max_int = int(np.max((V_int @ V_int.T)[comp_mask]))
            path = f"/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_{d}_r{k}.json"
            with open(path, "w") as f:
                json.dump({
                    "graph": f"complement(C_7^{d})",
                    "n_vertices": n,
                    "dimension_k": k,
                    "phi_box_ub": k + 1,
                    "theta_c7_pow": float(theta7 ** d),
                    "max_edge_dot_float": float(md),
                    "int_scale": 10000,
                    "max_int_edge_dot": max_int,
                    "n_comp_edges": int(np.sum(comp_mask)) // 2,
                    "vectors": U_mat.tolist(),
                }, f)
            print(f"    *** SAVED {path}: md={md:+.7f}, int(x10000) max_int_dot={max_int} "
                  f"{'< 0 LEAN-READY!!' if max_int < 0 else '>= 0'} ***")

    def eval_fg(U_mat, eps, mu):
        K = U_mat.shape[1]
        G = U_mat @ U_mat.T
        ed = G[comp_mask]
        md = float(np.max(ed))
        if md >= -1e-12:
            return None, None, md
        # C = (1/n) U^T U + eps I_K  (K x K SPD!)
        C = (U_mat.T @ U_mat) / n
        C[np.diag_indices(K)] += eps
        sign, logdet = np.linalg.slogdet(C)
        if sign <= 0:
            return None, None, md
        val_r = float(logdet)
        val_b = -(mu / m_edges) * float(np.sum(np.log(-ed)))
        # Grad of logdet wrt U: (2/n) U C^{-1}
        Cinv = np.linalg.inv(C)
        gR = (2.0 / n) * (U_mat @ Cinv)
        # Grad of log-barrier wrt U: 2 W U where W[i,j] = -(mu/m_edges)/G_ij
        W = np.zeros_like(G)
        W[comp_mask] = -(mu / m_edges) / ed
        gB = 2.0 * (W @ U_mat)
        gU = gR + gB
        gU = gU - np.sum(gU * U_mat, axis=1, keepdims=True) * U_mat
        return val_r + val_b, gU, md

    for stage_idx, (eps, mu, max_it) in enumerate(eps_mu_sched):
        if time.time() - t_global > total_budget_sec:
            print(f"  [Budget {total_budget_sec}s reached at rank k={U.shape[1]}]")
            break
        val, g, md = eval_fg(U, eps, mu)
        prev_U = None; prev_g = None; alpha = 0.5
        for it in range(max_it):
            if time.time() - t_global > total_budget_sec:
                break
            gn2 = float(np.sum(g * g))
            if gn2 < 1e-14:
                break
            if prev_U is not None and prev_U.shape == U.shape:
                dU = U - prev_U; dg = g - prev_g
                den = float(np.sum(dU * dg))
                alpha = max(1e-5, min(float(np.sum(dU * dU)) / den if den > 1e-16 else alpha * 1.5, 20.0))
            step = alpha
            acc = False
            for _ in range(25):
                Ut = normalize_rows(U - step * g)
                vt, gt, mdt = eval_fg(Ut, eps, mu)
                if vt is not None and vt <= val - 1e-5 * step * gn2:
                    prev_U, prev_g = U, g
                    U, val, g, md = Ut, vt, gt, mdt
                    acc = True
                    break
                step *= 0.5
            if not acc:
                break

            # Every 15 iters check if any dimensions can be dropped!
            if (it + 1) % 15 == 0 or it == max_it - 1:
                new_k, new_U, new_md, S = try_drop_dims(U)
                if new_k < U.shape[1]:
                    old_k = U.shape[1]
                    # Polish lightly if margin is very tight
                    if new_md > -0.005:
                        new_md, new_mind, new_U = bb_maximize_margin(comp_mask, new_U, betas=(200.0, 500.0), iters=60)
                    else:
                        new_mind = float(np.min((new_U @ new_U.T)[comp_mask]))
                    tag = "BEAT!!" if (new_k + 1) < theta7 ** d else "ok"
                    print(f"  [DROP {old_k:3d} -> {new_k:3d}] (Phi<={new_k+1:3d}, {(new_k+1)**(1/d):.5f}): "
                          f"margin=[{new_mind:+.3f}, {new_md:+.6f}] (s_min={S[-1]:.4f}) [{tag}] ({time.time()-t_global:.2f}s)")
                    U = new_U
                    save_if_good(new_k, U, new_md)
                    # Reset BB history & recompute val, g in new dimension!
                    prev_U = None; prev_g = None; alpha = 0.5
                    val, g, md = eval_fg(U, eps, mu)

        _, S, _ = np.linalg.svd(U, full_matrices=False)
        print(f"  [Stage {stage_idx} eps={eps:.1e} mu={mu:.1e} done] k={U.shape[1]}, "
              f"md={md:+.6f}, s_tail3={np.round(S[-3:], 4)} ({time.time()-t_global:.2f}s)")

    # Final margin polish!
    md_f, mind_f, U_f = bb_maximize_margin(comp_mask, U, betas=(200.0, 600.0, 1500.0), iters=120)
    k_f = U_f.shape[1]
    print(f"==> FINAL C_7^{d}: CERTIFIED k = {k_f} (Phi_Box <= {k_f+1}, {(k_f+1)**(1/d):.6f} vs theta={theta7:.6f}), "
          f"margin=[{mind_f:+.3f}, {md_f:+.7f}] ({time.time()-t_global:.2f}s)\n")
    save_if_good(k_f, U_f, md_f)
    return k_f, md_f, U_f


def main():
    rng = np.random.default_rng(42)

    print("=== [9A] Validation: O(k)-Equivariant Log-Det/Log-Barrier Collapse on C_7^2 (rank 24 -> ??) ===")
    _, mask2 = build_c7_pow_comp_mask(2)
    V2, theta7 = build_lovasz_factors(2)
    U2 = normalize_rows(V2 + 1e-3 * rng.standard_normal(V2.shape))
    logdet_rank_collapse(mask2, U2, d=2, theta7=theta7, save_le=0, total_budget_sec=6.0)

    print(f"=== [9B] O(k)-Equivariant Log-Det/Log-Barrier Collapse on C_7^3 (rank 124 -> target <= 35, theta^3={theta7**3:.4f}) ===")
    _, mask3 = build_c7_pow_comp_mask(3)
    V3, _ = build_lovasz_factors(3)
    U3 = normalize_rows(V3 + 1e-4 * rng.standard_normal(V3.shape))
    logdet_rank_collapse(
        mask3, U3, d=3, theta7=theta7, save_le=40,
        eps_mu_sched=[
            (3e-2, 4e-2, 200),
            (1e-2, 1.5e-2, 250),
            (3e-3, 5e-3, 300),
            (8e-4, 1.5e-3, 350),
            (2e-4, 4e-4, 400),
            (5e-5, 1e-4, 400),
        ],
        total_budget_sec=40.0
    )


if __name__ == "__main__":
    main()
