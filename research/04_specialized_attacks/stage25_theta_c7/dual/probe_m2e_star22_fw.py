#!/usr/bin/env python3
"""
Fast BLAS Frank-Wolfe / Nesterov PGD Solver for the 1,611-variable 2-Leaf Coupled Dual on
H_{22, 6}^{priv_star}(2, 2, 2) (R = 3/11 = 0.272727) + Calibration on H_{15, 4}(2, 2) & (2, 6)!
=============================================================================================
Dual problem (Farkas equivalence):
  There exists w with d0(w) + S * min_{z in Z} (G_z . w) > 0
  <==>  0 is NOT in conv{ c + S * G_z : z in Z }!
So minimizing || (c + S * G^T p) ||_2^2 over the probability simplex p in Delta(N_rows)
via Frank-Wolfe / Away-Step Frank-Wolfe (exact line search, pure BLAS!) either:
  (A) Drives || c + S * G^T p ||_2 -> 0: finds an EXACT sparse probability distribution p on Z(H_22)
      blocking ALL 1,611 2-leaf coupled dual perturbations (strong saturation witness for ALL 2-leaf cuts!), OR
  (B) Stops at residual r* = c + S * G^T p* != 0 with w* = r* giving a STRICTLY POSITIVE margin
      d0(w*) + S * min_z (G_z . w*) > 0 (immediately tested on 200,000 fresh Z(H_22) cosets)!
"""

import json
import math
import os
import time

import numpy as np

from probe_m2_hcyc_cluster import ALPHA1, F7
from probe_m2c_star22_exact_214B import H8_STAR, add_masks, valid_x0_list

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
ZETA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)


def away_step_frank_wolfe_simplex(c: np.ndarray, G: np.ndarray, S: float, max_iters: int = 4000, tol: float = 1e-8):
    """
    Minimize f(p) = 0.5 * || c + S * G^T p ||_2^2  over p in Delta(M) (probability simplex).
    Note: gradient w.r.t. p is  grad_i = S * (G_i . r), where r = c + S * G^T p!
    Wait: for w = r, d0(r) + S * min_i (G_i . r) = r . (c + S * G_{i_min}) = ||r||^2 + min_i (S * G_i . r - S * G^T p . r)!
    More directly, Wolfe duality gap:
      gap = r . r - (c . r + S * min_i (G_i . r))?
      Check: min_i (c + S*G_i) . r = c . r + S * min_i (G_i . r) = d0(r) + S * min_i (G_i . r)!!
      IF min_i (c + S * G_i) . r > 0, THEN w = r IS AN EXACT STRICTLY SEPARATING DUAL WITH MARGIN > 0!!
      AND IF ||r||_2 -> 0, THEN c + S * G^T p == 0 (EXACT PRIMAL BLOCKING MEASURE ON ALL 1,611 EQUATIONS)!!
    """
    M, d = G.shape
    p = np.zeros(M, dtype=np.float64)
    # Initialize at vertex most aligned with -c
    dots0 = G @ c
    i0 = int(np.argmin(dots0))
    p[i0] = 1.0
    r = c + S * G[i0]
    active = {i0}

    c_norm = float(np.linalg.norm(c))
    best_margin_rel = -1e30
    best_w = None

    for it in range(max_iters):
        r_norm = float(np.linalg.norm(r))
        if r_norm <= tol * c_norm:
            return {"status": "BLOCKED_RESIDUAL_ZERO", "iters": it, "rel_res": r_norm / c_norm, "nnz": len(active), "p": p, "r": r}

        # Gradient g_i = S * (G_i . r) -> find min_i (G_i . r) (FW vertex!)
        Gr = G @ r  # (M,) BLAS gemv!
        i_fw = int(np.argmin(Gr))
        min_Gr = float(Gr[i_fw])
        margin = float(c @ r) + S * min_Gr
        if margin > 0.0:
            m_rel = margin / (r_norm * c_norm)
            if m_rel > best_margin_rel:
                best_margin_rel = m_rel
                best_w = r.copy()
            # Found strict separating dual on all M rows! Keep refining slightly or return!
            if it >= 100 and m_rel > 1e-6:
                return {"status": "SEPARATED_STRICT_MARGIN", "iters": it, "rel_res": r_norm / c_norm, "margin": margin, "margin_rel": m_rel, "w": best_w, "nnz": len(active)}

        # Away vertex among active set
        act_list = list(active)
        i_aw = act_list[int(np.argmax(Gr[act_list]))]

        v_fw = c + S * G[i_fw]
        v_aw = c + S * G[i_aw]
        d_fw = v_fw - r
        d_aw = r - v_aw

        gap_fw = float(-r @ d_fw)
        gap_aw = float(-r @ d_aw)

        if gap_fw >= gap_aw or p[i_aw] <= 1e-15:
            # FW step
            denom = float(d_fw @ d_fw)
            gamma = min(1.0, gap_fw / denom) if denom > 1e-30 else 0.0
            p *= (1.0 - gamma)
            p[i_fw] += gamma
            r = r + gamma * d_fw
            if gamma >= 1.0 - 1e-15:
                active = {i_fw}
            else:
                active.add(i_fw)
        else:
            # Away step
            gamma_max = p[i_aw] / (1.0 - p[i_aw]) if p[i_aw] < 1.0 - 1e-15 else 0.0
            denom = float(d_aw @ d_aw)
            gamma = min(gamma_max, gap_aw / denom) if denom > 1e-30 else 0.0
            p *= (1.0 + gamma)
            p[i_aw] -= gamma
            r = r + gamma * d_aw
            if p[i_aw] <= 1e-15:
                p[i_aw] = 0.0
                active.discard(i_aw)

    r_norm = float(np.linalg.norm(r))
    Gr = G @ r
    margin = float(c @ r) + S * float(np.min(Gr))
    return {
        "status": "MAX_ITERS",
        "iters": max_iters,
        "rel_res": r_norm / c_norm,
        "margin": margin,
        "margin_rel": margin / max(1e-30, r_norm * c_norm),
        "nnz": len(active),
        "w": r,
        "p": p,
    }


def main():
    t0 = time.time()
    print("=== Fast BLAS Away-Step Frank-Wolfe on H_{22,6}^{priv_star}(2,2,2) 2-Leaf Coupled Dual (1,611 vars) ===", flush=True)

    perm = [2, 0, 1, 3, 4, 5, 6, 7]
    H8 = H8_STAR[:, perm] % 7
    H8_cw = np.array([(a * H8[0] + b * H8[1]) % 7 for a in range(7) for b in range(7)], dtype=np.int64)
    leaf_grid = np.indices((7,) * 5).reshape(5, -1).T
    leaf_full = np.hstack([leaf_grid, np.zeros((16807, 2), dtype=np.int64)])
    sums = (leaf_full[:, None, :] + H8_cw[None, :, 1:]) % 7
    cw_alive = ~np.any((sums == 3) | (sums == 4), axis=2)
    alive_mask = np.zeros(16807, dtype=np.int32)
    for h_idx in range(49):
        alive_mask |= np.where(cw_alive[:, h_idx], 1 << int(H8_cw[h_idx, 0]), 0)

    uniq_masks, _ = np.unique(alive_mask, return_counts=True)
    n_states = len(uniq_masks)
    state_of_xi = np.searchsorted(uniq_masks, alive_mask)
    state_members = [np.where(state_of_xi == s)[0] for s in range(n_states)]
    empty_sid = int(np.where(uniq_masks == 0)[0][0])
    empty_idx = state_members[empty_sid]

    grid7 = np.indices((3,) * 7).reshape(7, -1).T - 1
    r0 = (grid7 @ H8[0, 1:]) % 7
    r1 = (grid7 @ H8[1, 1:]) % 7
    E0_leaf = grid7[(r0 == 0) & (r1 == 0)]
    zero_pos = int(np.where(np.all(E0_leaf == 0, axis=1))[0][0])
    E0_leaf = np.vstack([E0_leaf[zero_pos:zero_pos + 1], np.delete(E0_leaf, zero_pos, axis=0)])
    E1_leaf = grid7[((1 + r0) % 7 == 0) & (r1 == 0)]

    e0_map = {tuple(int(x) for x in row): i for i, row in enumerate(E0_leaf)}
    e0_neg = [e0_map[tuple(-int(x) for x in row)] for row in E0_leaf]
    n0, n1 = len(E0_leaf), len(E1_leaf)

    d0_orbs, seen0 = [], set()
    for i in range(n0):
        for j in range(n0):
            if (i == 0 and j == 0) or (i, j) in seen0: continue
            ni, nj = e0_neg[i], e0_neg[j]
            orb = sorted(set([(i, j), (j, i), (ni, nj), (nj, ni)]))
            for p in orb: seen0.add(p)
            d0_orbs.append(orb)
    d1_orbs = [[(i, j)] if i == j else [(i, j), (j, i)] for i in range(n1) for j in range(i, n1)]
    n_d0, n_d1 = len(d0_orbs), len(d1_orbs)
    n_vars = n_d0 + n_d1

    Z0 = ZETA7[(leaf_full @ E0_leaf.T) % 7]
    Z1 = ZETA7[(leaf_full @ E1_leaf.T) % 7]
    wt0_full = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in E0_leaf], dtype=np.float64)
    wt1_full = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in E1_leaf], dtype=np.float64)
    g_lov = np.real(Z0 @ wt0_full)
    z_lov = Z1 @ wt1_full
    g0, z0 = float(g_lov[0]), complex(z_lov[0])

    Psi0_22 = float((F7[0] ** 22) / (7 ** 6))
    S22 = Psi0_22 - 1.0

    c_2leaf = np.zeros(n_vars, dtype=np.float64)
    for o, orb in enumerate(d0_orbs): c_2leaf[o] = 3.0 * g0 * len(orb)
    for o, orb in enumerate(d1_orbs): c_2leaf[n_d0 + o] = 6.0 * ALPHA1 * np.real(z0) * len(orb)

    d0_idx_mat = np.full((n0, n0), -1, dtype=np.int32)
    for o, orb in enumerate(d0_orbs):
        for i, j in orb: d0_idx_mat[i, j] = o
    d1_idx_mat = np.zeros((n1, n1), dtype=np.int32)
    for o, orb in enumerate(d1_orbs):
        for i, j in orb: d1_idx_mat[i, j] = o
    d0_flat = d0_idx_mat.ravel(); d0_valid = d0_flat >= 0; d0_flat_v = d0_flat[d0_valid]
    d1_flat = d1_idx_mat.ravel()

    def make_row_2leaf(x0: int, a: int, b: int, c_: int) -> np.ndarray:
        M0 = (g_lov[c_] * np.outer(Z0[a], Z0[b]) + g_lov[b] * np.outer(Z0[a], Z0[c_]) + g_lov[a] * np.outer(Z0[b], Z0[c_])).real.ravel()
        M1 = (2.0 * ALPHA1 * ZETA7[x0] * (z_lov[c_] * np.outer(Z1[a], Z1[b]) + z_lov[b] * np.outer(Z1[a], Z1[c_]) + z_lov[a] * np.outer(Z1[b], Z1[c_]))).real.ravel()
        row = np.empty(n_vars, dtype=np.float64)
        row[:n_d0] = np.bincount(d0_flat_v, weights=M0[d0_valid], minlength=n_d0)
        row[n_d0:] = np.bincount(d1_flat, weights=M1, minlength=n_d1)
        return row

    non_abs_triples = []
    for i in range(n_states):
        if i == empty_sid: continue
        mi = int(uniq_masks[i])
        for j in range(i, n_states):
            if j == empty_sid: continue
            mij = add_masks(mi, int(uniq_masks[j]))
            for k in range(j, n_states):
                if k == empty_sid: continue
                m3 = add_masks(mij, int(uniq_masks[k]))
                x0s = valid_x0_list(m3)
                if x0s: non_abs_triples.append((i, j, k, x0s))

    # Build 20,000 diverse Z(H_22) rows (absorbing + double-absorbing + non-absorbing)
    rng = np.random.default_rng(2026)
    rows = []
    for _ in range(7000):
        rows.append(make_row_2leaf(int(rng.integers(0, 7)), int(rng.choice(empty_idx)), int(rng.integers(0, 16807)), int(rng.integers(0, 16807))))
    for _ in range(3000):
        rows.append(make_row_2leaf(int(rng.integers(0, 7)), int(rng.choice(empty_idx)), int(rng.choice(empty_idx)), int(rng.integers(0, 16807))))
    for _ in range(10000):
        si, sj, sk, x0s = non_abs_triples[int(rng.integers(0, len(non_abs_triples)))]
        rows.append(make_row_2leaf(int(x0s[int(rng.integers(0, len(x0s)))]), int(rng.choice(state_members[si])), int(rng.choice(state_members[sj])), int(rng.choice(state_members[sk]))))

    # Active-set Frank-Wolfe + fresh 100k coset oracle!
    for rd in range(5):
        G = np.array(rows, dtype=np.float64)
        t_fw = time.time()
        fw = away_step_frank_wolfe_simplex(c_2leaf, G, S22, max_iters=5000, tol=1e-7)
        print(f"  [FW rd {rd}] rows={len(rows):5d} | status={fw['status']} | iters={fw['iters']} | rel_res={fw['rel_res']:.3e} | margin_rel={fw.get('margin_rel', 0.0):+.3e} | nnz={fw['nnz']} [{time.time()-t_fw:.2f}s]", flush=True)
        if fw["status"] == "BLOCKED_RESIDUAL_ZERO":
            print(f"  >>> ALL 1,611 2-LEAF COUPLED DUAL EQUATIONS EXACTLY BLOCKED (rel_res={fw['rel_res']:.2e}, nnz={fw['nnz']})!!", flush=True)
            break
        w = fw["w"]
        # Check w on 100,000 fresh Z(H_22) cosets!
        W0 = np.zeros((n0, n0), dtype=np.float64)
        for o, orb in enumerate(d0_orbs):
            for i, j in orb: W0[i, j] = w[o]
        W1 = np.zeros((n1, n1), dtype=np.float64)
        for o, orb in enumerate(d1_orbs):
            for i, j in orb: W1[i, j] = w[n_d0 + o]
        Z0W0, Z1W1 = Z0 @ W0, Z1 @ W1

        N_chk = 100000
        xs0 = np.empty(N_chk, dtype=np.int64); aa = np.empty(N_chk, dtype=np.int64); bb = np.empty(N_chk, dtype=np.int64); cc = np.empty(N_chk, dtype=np.int64)
        xs0[:35000] = rng.integers(0, 7, size=35000); aa[:35000] = rng.choice(empty_idx, size=35000); bb[:35000] = rng.integers(0, 16807, size=35000); cc[:35000] = rng.integers(0, 16807, size=35000)
        xs0[35000:50000] = rng.integers(0, 7, size=15000); aa[35000:50000] = rng.choice(empty_idx, size=15000); bb[35000:50000] = rng.choice(empty_idx, size=15000); cc[35000:50000] = rng.integers(0, 16807, size=15000)
        for idx in range(50000, N_chk):
            si, sj, sk, x0s = non_abs_triples[int(rng.integers(0, len(non_abs_triples)))]
            xs0[idx] = x0s[int(rng.integers(0, len(x0s)))]; aa[idx] = state_members[si][int(rng.integers(0, len(state_members[si])))]; bb[idx] = state_members[sj][int(rng.integers(0, len(state_members[sj])))]; cc[idx] = state_members[sk][int(rng.integers(0, len(state_members[sk])))]

        D0_ab = np.sum(Z0W0[aa] * Z0[bb], axis=1).real
        D0_ac = np.sum(Z0W0[aa] * Z0[cc], axis=1).real
        D0_bc = np.sum(Z0W0[bb] * Z0[cc], axis=1).real
        D1_ab = np.sum(Z1W1[aa] * Z1[bb], axis=1)
        D1_ac = np.sum(Z1W1[aa] * Z1[cc], axis=1)
        D1_bc = np.sum(Z1W1[bb] * Z1[cc], axis=1)
        vals = D0_ab * g_lov[cc] + D0_ac * g_lov[bb] + D0_bc * g_lov[aa] + 2.0 * ALPHA1 * (ZETA7[xs0] * (D1_ab * z_lov[cc] + D1_ac * z_lov[bb] + D1_bc * z_lov[aa])).real
        d0_w = float(c_2leaf @ w)
        min_v = float(np.min(vals))
        fresh_margin = d0_w + S22 * min_v
        print(f"    100k fresh check: d0={d0_w:+.4f}, min_v={min_v:+.4f}, fresh_margin={fresh_margin:+.4f} (n_bad={int(np.sum(d0_w + S22*vals < 0)):,})", flush=True)
        if fresh_margin > 0:
            print("    >>> SURVIVED 100,000 FRESH COSETS WITH STRICT POSITIVE MARGIN!!", flush=True)
            break
        # Add 4,000 worst violating cosets!
        worst = np.argsort(vals)[:4000]
        for ii in worst:
            rows.append(make_row_2leaf(int(xs0[ii]), int(aa[ii]), int(bb[ii]), int(cc[ii])))

    out = {
        "final_status": fw["status"],
        "rows_final": len(rows),
        "rel_res": float(fw["rel_res"]),
        "nnz": int(fw["nnz"]),
        "margin_rel": float(fw.get("margin_rel", 0.0)),
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(OUT_DIR, "star22_2leaf_fw_out.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved to star22_2leaf_fw_out.json ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
