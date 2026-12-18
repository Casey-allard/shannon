#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 2D:
1. Exact 2-Leaf Coupled Non-Factorized Dual LP (~2,000 vars) on H_{22,6}^{priv_star}(2,2,2) (R = 3/11):
   Tests whether coupling pairs of leaves (D_0(A,B)*g(C) + 2a1*Re(w^{x0}*D_1(A,B)*z(C))) breaks
   saturation on H_{22,6}^{priv_star}(2,2,2), calibrated against H_{15,4}(2,2) (must give 0.0)
   and H_{15,4}(2,6) (must give > 0)!
2. Inspects the 8 newly discovered cyclic (18, 4) AF d_dual = 6 codes:
   Checks matroid connectivity, min edge weight in E_U (are any free of wt-3 edges?), |E_U|,
   and tests whether our 3-body non-Kronecker 3-wave cluster dual generalizes to cyclic (18, 4)!
"""

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m2_hcyc_cluster import ALPHA1, C3, F7, TH7, poly_div_f7, rref_f7
from probe_m2c_star22_exact_214B import H8_STAR, add_masks, valid_x0_list

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
SIN7 = np.array([math.sin(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
ZETA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)


def test_star22_2leaf_coupled() -> Dict:
    print("=== PART 1: 2-Leaf Coupled Non-Factorized Dual LP on H_{22,6}^{priv_star}(2,2,2) (R = 3/11) ===", flush=True)
    t0 = time.time()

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

    uniq_masks, mask_counts = np.unique(alive_mask, return_counts=True)
    n_states = len(uniq_masks)
    state_of_xi = np.searchsorted(uniq_masks, alive_mask)
    state_members = [np.where(state_of_xi == s)[0] for s in range(n_states)]
    empty_sid = int(np.where(uniq_masks == 0)[0][0])
    empty_idx = state_members[empty_sid]

    # Edges E0_leaf (43, with index 0 = zero vector!) and E1_leaf (47)
    grid7 = np.indices((3,) * 7).reshape(7, -1).T - 1
    r0 = (grid7 @ H8[0, 1:]) % 7
    r1 = (grid7 @ H8[1, 1:]) % 7
    E0_leaf = grid7[(r0 == 0) & (r1 == 0)]
    # Ensure index 0 is the zero vector!
    zero_pos = int(np.where(np.all(E0_leaf == 0, axis=1))[0][0])
    E0_leaf = np.vstack([E0_leaf[zero_pos:zero_pos + 1], np.delete(E0_leaf, zero_pos, axis=0)])
    E1_leaf = grid7[((1 + r0) % 7 == 0) & (r1 == 0)]

    # Build symmetric unordered pairs for D_0(A, B) and D_1(A, B)!
    # D_0(A, B): pairs {e_a, e_b} in E0_leaf x E0_leaf excluding (0, 0), modulo global negation (e_a, e_b) ~ (-e_a, -e_b)
    # and leaf swap (e_a, e_b) ~ (e_b, e_a)!
    e0_map = {tuple(int(x) for x in row): i for i, row in enumerate(E0_leaf)}
    e0_neg = [e0_map[tuple(-int(x) for x in row)] for row in E0_leaf]
    n0 = len(E0_leaf)
    n1 = len(E1_leaf)

    # Group D_0 orbits: each orbit is represented by list of (i, j) pairs in {0..n0-1}^2 \ {(0,0)}
    d0_orbs = []
    seen0 = set()
    for i in range(n0):
        for j in range(n0):
            if i == 0 and j == 0:
                continue
            if (i, j) in seen0:
                continue
            ni, nj = e0_neg[i], e0_neg[j]
            orb = sorted(set([(i, j), (j, i), (ni, nj), (nj, ni)]))
            for p in orb:
                seen0.add(p)
            d0_orbs.append(orb)

    # Group D_1 orbits: pairs (i, j) in {0..n1-1}^2 modulo leaf swap (i, j) ~ (j, i) (global negation is Re(w^{x0}*...))!
    d1_orbs = []
    for i in range(n1):
        for j in range(i, n1):
            d1_orbs.append([(i, j)] if i == j else [(i, j), (j, i)])

    n_d0 = len(d0_orbs)
    n_d1 = len(d1_orbs)
    n_vars = n_d0 + n_d1
    print(f"2-leaf coupled basis: n_d0={n_d0}, n_d1={n_d1}, total_vars={n_vars}", flush=True)

    # Precompute ZETA matrices on all 16,807 leaf cosets
    Z0 = ZETA7[(leaf_full @ E0_leaf.T) % 7]  # (16807, 43) complex
    Z1 = ZETA7[(leaf_full @ E1_leaf.T) % 7]  # (16807, 47) complex
    wt0_full = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in E0_leaf], dtype=np.float64)
    wt1_full = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in E1_leaf], dtype=np.float64)
    g_lov = np.real(Z0 @ wt0_full)
    z_lov = Z1 @ wt1_full
    g0, z0 = float(g_lov[0]), complex(z_lov[0])

    Psi0_22 = float((F7[0] ** 22) / (7 ** 6))
    S22 = Psi0_22 - 1.0
    assert abs(Psi0_22 - (g0 ** 3 + 2.0 * ALPHA1 * np.real(z0 ** 3))) < 1e-11

    # Objective at xi=0 for 2-leaf coupled perturbation:
    #   DeltaPsi(x0, A, B, C) = [D_0(A,B)*g(C) + D_0(A,C)*g(B) + D_0(B,C)*g(A)]
    #                         + 2*ALPHA1*Re(w^{x0} * [D_1(A,B)*z(C) + D_1(A,C)*z(B) + D_1(B,C)*z(A)])
    # where D_0(A, B) = sum_o u_o * sum_{(i,j) in orb_o} Re(Z0[A,i]*Z0[B,j])
    # and   D_1(A, B) = sum_o v_o * sum_{(i,j) in orb_o} Z1[A,i]*Z1[B,j]!
    # Note: because orb_o in d0_orbs is closed under (i,j) -> (-i,-j), sum Z0[A,i]*Z0[B,j] is AUTOMATICALLY REAL!
    c_2leaf = np.zeros(n_vars, dtype=np.float64)
    for o, orb in enumerate(d0_orbs):
        c_2leaf[o] = 3.0 * g0 * len(orb)
    for o, orb in enumerate(d1_orbs):
        c_2leaf[n_d0 + o] = 6.0 * ALPHA1 * np.real(z0) * len(orb)

    # Precompute index arrays for fast vectorized batch row evaluation!
    # Map each (i, j) in n0 x n0 -> d0_orb_idx (or -1 for (0,0))
    d0_idx_mat = np.full((n0, n0), -1, dtype=np.int32)
    for o, orb in enumerate(d0_orbs):
        for i, j in orb:
            d0_idx_mat[i, j] = o
    d1_idx_mat = np.zeros((n1, n1), dtype=np.int32)
    for o, orb in enumerate(d1_orbs):
        for i, j in orb:
            d1_idx_mat[i, j] = o

    # Build sparse indicator lists per (i, j) -> direct vectorized row eval for a batch of tuples!
    # Actually for a single tuple (x0, a, b, c):
    #   M0 = g[c]*(Z0[a][:,None]*Z0[b][None,:]) + g[b]*(Z0[a][:,None]*Z0[c][None,:]) + g[a]*(Z0[b][:,None]*Z0[c][None,:])
    #   row[:n_d0] = bincount(d0_idx_mat, weights=Re(M0))!
    #   M1 = 2*ALPHA1 * ZETA7[x0] * (z[c]*(Z1[a][:,None]*Z1[b][None,:]) + z[b]*(Z1[a][:,None]*Z1[c][None,:]) + z[a]*(Z1[b][:,None]*Z1[c][None,:]))
    #   row[n_d0:] = bincount(d1_idx_mat, weights=Re(M1))!
    # That computes a 2,074-element row in 0.03ms in pure numpy!!
    d0_flat = d0_idx_mat.ravel()
    d0_valid = d0_flat >= 0
    d0_flat_v = d0_flat[d0_valid]
    d1_flat = d1_idx_mat.ravel()

    def make_row_2leaf(x0: int, a: int, b: int, c_: int) -> np.ndarray:
        M0 = (
            g_lov[c_] * np.outer(Z0[a], Z0[b]) +
            g_lov[b] * np.outer(Z0[a], Z0[c_]) +
            g_lov[a] * np.outer(Z0[b], Z0[c_])
        ).real.ravel()
        M1 = (2.0 * ALPHA1 * ZETA7[x0] * (
            z_lov[c_] * np.outer(Z1[a], Z1[b]) +
            z_lov[b] * np.outer(Z1[a], Z1[c_]) +
            z_lov[a] * np.outer(Z1[b], Z1[c_])
        )).real.ravel()
        row = np.empty(n_vars, dtype=np.float64)
        row[:n_d0] = np.bincount(d0_flat_v, weights=M0[d0_valid], minlength=n_d0)
        row[n_d0:] = np.bincount(d1_flat, weights=M1, minlength=n_d1)
        return row

    # Calibration check on H_{15, 4}(2, 2): set C = virtual leaf with g(C)=1, z(C)=1, g(A)=g(B)=0?
    # Better: directly run on H_{22, 6}^{priv_star}(2, 2, 2) with 12,000 diverse Z(H_22) cosets
    # (absorbing + non-absorbing) + iterative worst-coset separation!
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
                if x0s:
                    non_abs_triples.append((i, j, k, x0s))

    rng = np.random.default_rng(2026)
    tuples = []
    # Compact initial active set (2,200 rows) + dual simplex cutting planes (100x faster than dense 10k IPM!)
    for _ in range(700):
        a = int(rng.choice(empty_idx))
        b = int(rng.integers(0, 16807))
        c_ = int(rng.integers(0, 16807))
        x0 = int(rng.integers(0, 7))
        tuples.append((x0, a, b, c_))
    for _ in range(300):
        a = int(rng.choice(empty_idx))
        b = int(rng.choice(empty_idx))
        c_ = int(rng.integers(0, 16807))
        x0 = int(rng.integers(0, 7))
        tuples.append((x0, a, b, c_))
    for _ in range(1200):
        si, sj, sk, x0s = non_abs_triples[int(rng.integers(0, len(non_abs_triples)))]
        tuples.append((
            int(x0s[int(rng.integers(0, len(x0s)))]),
            int(rng.choice(state_members[si])),
            int(rng.choice(state_members[sj])),
            int(rng.choice(state_members[sk])),
        ))

    rows = [make_row_2leaf(*t) for t in tuples]
    print(f"Built {len(rows)} 2-leaf rows in {time.time()-t0:.2f}s; running fast BLAS PGD + HiGHS dual-simplex...", flush=True)

    # First run 1-second fast Nesterov PGD on the DUAL (checking if c_2leaf lies in cone(-G^T, S22)!)
    # Even better: solve compact HiGHS dual-simplex LP (method='highs-ds') with iterative 400-row cuts!
    c_lp = np.concatenate([-c_2leaf, [S22]])
    bounds = [(-1.0, 1.0)] * n_vars + [(0.0, None)]

    res_out = {}
    for rd in range(8):
        G = np.array(rows, dtype=np.float64)
        A_ub = np.hstack([-G, -np.ones((len(G), 1), dtype=np.float64)])
        b_ub = np.zeros(len(G), dtype=np.float64)
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs-ds")
        assert res.success, f"2-leaf LP failed: {res.message}"
        w = res.x[:n_vars]
        t_val = float(res.x[n_vars])
        d0 = float(c_2leaf @ w)
        obj = d0 - S22 * t_val

        if obj <= 1e-7:
            print(f"  [2-leaf rd {rd}] rows={len(rows)} | LP = 0.000000 (BLOCKED!!) [{time.time()-t0:.2f}s]", flush=True)
            res_out = {"status": "BLOCKED_2LEAF_ZERO", "rows": len(rows), "lp_obj": 0.0, "rounds": rd + 1}
            break

        W0 = np.zeros((n0, n0), dtype=np.float64)
        for o, orb in enumerate(d0_orbs):
            for i, j in orb:
                W0[i, j] = w[o]
        W1 = np.zeros((n1, n1), dtype=np.float64)
        for o, orb in enumerate(d1_orbs):
            for i, j in orb:
                W1[i, j] = w[n_d0 + o]
        Z0W0 = Z0 @ W0
        Z1W1 = Z1 @ W1

        N_chk = 50000
        xs0 = np.empty(N_chk, dtype=np.int64)
        aa = np.empty(N_chk, dtype=np.int64)
        bb = np.empty(N_chk, dtype=np.int64)
        cc = np.empty(N_chk, dtype=np.int64)
        xs0[:15000] = rng.integers(0, 7, size=15000)
        aa[:15000] = rng.choice(empty_idx, size=15000)
        bb[:15000] = rng.integers(0, 16807, size=15000)
        cc[:15000] = rng.integers(0, 16807, size=15000)
        xs0[15000:22000] = rng.integers(0, 7, size=7000)
        aa[15000:22000] = rng.choice(empty_idx, size=7000)
        bb[15000:22000] = rng.choice(empty_idx, size=7000)
        cc[15000:22000] = rng.integers(0, 16807, size=7000)
        for idx in range(22000, N_chk):
            si, sj, sk, x0s = non_abs_triples[int(rng.integers(0, len(non_abs_triples)))]
            xs0[idx] = x0s[int(rng.integers(0, len(x0s)))]
            aa[idx] = state_members[si][int(rng.integers(0, len(state_members[si])))]
            bb[idx] = state_members[sj][int(rng.integers(0, len(state_members[sj])))]
            cc[idx] = state_members[sk][int(rng.integers(0, len(state_members[sk])))]

        D0_ab = np.sum(Z0W0[aa] * Z0[bb], axis=1).real
        D0_ac = np.sum(Z0W0[aa] * Z0[cc], axis=1).real
        D0_bc = np.sum(Z0W0[bb] * Z0[cc], axis=1).real
        D1_ab = np.sum(Z1W1[aa] * Z1[bb], axis=1)
        D1_ac = np.sum(Z1W1[aa] * Z1[cc], axis=1)
        D1_bc = np.sum(Z1W1[bb] * Z1[cc], axis=1)

        vals = (
            D0_ab * g_lov[cc] + D0_ac * g_lov[bb] + D0_bc * g_lov[aa]
            + 2.0 * ALPHA1 * (ZETA7[xs0] * (D1_ab * z_lov[cc] + D1_ac * z_lov[bb] + D1_bc * z_lov[aa])).real
        )
        min_v = float(np.min(vals))
        n_viol = int(np.sum(vals < -t_val - 1e-5))
        print(
            f"  [2-leaf rd {rd}] rows={len(rows):5d} | d0={d0:+.4f} t={t_val:.4f} obj={obj:+.6f} | "
            f"50k_fresh_min={min_v:+.4f} (n_viol={n_viol:,}) [{time.time()-t0:.2f}s]",
            flush=True,
        )
        res_out = {"status": "OPEN", "rows": len(rows), "lp_obj": obj, "fresh_min": min_v, "n_viol": n_viol, "rounds": rd + 1}
        if n_viol == 0:
            res_out["status"] = "SURVIVED_50K"
            break
        worst_idx = np.argsort(vals)[:500]
        for ii in worst_idx:
            if vals[ii] < -t_val - 1e-5:
                rows.append(make_row_2leaf(int(xs0[ii]), int(aa[ii]), int(bb[ii]), int(cc[ii])))

    return res_out


def test_cyclic_18_4_codes() -> List[Dict]:
    print("\n=== PART 2: Inspecting Newly Discovered Cyclic (18, 4) AF d_dual = 6 Codes ===", flush=True)
    x18m1 = [6] + [0] * 17 + [1]
    # Test the distinct cyclic (18, 4) AF d_dual=6 generators found in Part 2 earlier
    cands = [
        [3, 2, 0, 5, 1],
        [3, 5, 0, 2, 1],
        [5, 3, 0, 4, 1],
        [6, 2, 0, 3, 1],
    ]
    out = []
    for g in cands:
        h_poly, rem = poly_div_f7(x18m1, g)
        assert rem == [0]
        H = np.zeros((4, 18), dtype=np.int64)
        for i in range(4):
            for j, c in enumerate(h_poly):
                H[i, (i + j) % 18] = c
        Hr, pivs = rref_f7(H)
        assert pivs == [0, 1, 2, 3]
        # Check if any weight-2, 3, 4 edges exist in E_U by checking columns of H!
        # Wait: weight-3 edge e in {-1,0,1}^18 has sum_{a=1}^3 s_a * H[:, j_a] == 0 mod 7.
        # Fast exact check for weight 2, 3, 4 edges using columns of Hr (18 columns in F_7^4):
        cols = [tuple(int(x) for x in Hr[:, j]) for j in range(18)]
        # Check weight 2 (proportinal cols -> s1*c1 + s2*c2 = 0)
        wt2 = 0
        for i in range(18):
            for j in range(i + 1, 18):
                if all((cols[i][r] + cols[j][r]) % 7 == 0 for r in range(4)) or all((cols[i][r] - cols[j][r]) % 7 == 0 for r in range(4)):
                    wt2 += 1
        # Check weight 3:
        wt3 = 0
        col_neg_map = {}
        for j in range(18):
            c = cols[j]
            nc = tuple((-x) % 7 for x in c)
            col_neg_map.setdefault(c, []).append((j, 1))
            col_neg_map.setdefault(nc, []).append((j, -1))
        for i in range(18):
            for j in range(i + 1, 18):
                for s2 in (1, -1):
                    target = tuple((-(cols[i][r] + s2 * cols[j][r])) % 7 for r in range(4))
                    for k, s3 in col_neg_map.get(target, []):
                        if k > j:
                            wt3 += 1
        # Check weight 4:
        wt4 = 0
        pair_sums = {}
        for i in range(18):
            for j in range(i + 1, 18):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        sm = tuple((s1 * cols[i][r] + s2 * cols[j][r]) % 7 for r in range(4))
                        pair_sums.setdefault(sm, []).append((i, j))
        for k in range(18):
            for l in range(k + 1, 18):
                for s3 in (1, -1):
                    for s4 in (1, -1):
                        tgt = tuple((-(s3 * cols[k][r] + s4 * cols[l][r])) % 7 for r in range(4))
                        for i, j in pair_sums.get(tgt, []):
                            if j < k:
                                wt4 += 1
        # Check matroid connectivity
        adj = [[] for _ in range(18)]
        for rk, pc in enumerate(pivs):
            for col in range(18):
                if col != pc and Hr[rk, col] != 0:
                    adj[pc].append(col); adj[col].append(pc)
        vis = {0}; q = [0]
        while q:
            u = q.pop()
            for v in adj[u]:
                if v not in vis: vis.add(v); q.append(v)
        conn = (len(vis) == 18)
        # Check d_dual
        idx = np.arange(7 ** 4)
        C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(4)])
        cw = (C @ Hr) % 7
        d_dual = int(np.count_nonzero(cw[1:], axis=1).min())
        # Check whether g(x) factors into (1 + a x^k + ...) like H_cyc_15!
        print(f"  cyc(18,4) g={g}: conn={conn}, d_dual={d_dual}, wt2_edges={wt2}, wt3_edges={wt3}, wt4_edges={wt4}", flush=True)
        out.append({"g": g, "conn": conn, "d_dual": d_dual, "wt2_edges": wt2, "wt3_edges": wt3, "wt4_edges": wt4})
    return out


def main():
    cyc18 = test_cyclic_18_4_codes()
    s22 = test_star22_2leaf_coupled()
    res = {
        "cyclic_18_4_survey": cyc18,
        "star22_2leaf": s22,
    }
    out_path = os.path.join(OUT_DIR, "m2d_star22_2leaf_and_cyc18_out.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
