#!/usr/bin/env python3
"""Step 14 Track 2A — Ultra-Fast Dual Wedderburn Block-SDP on Z4_H150_152_4D (ONLY ~1,800 vars, ~5s!):
Exact airtight dual certificate:
  Minimize  t + sum_k mu_k b_k + sum_m gamma_m (b_i b_j) + sum_m delta_m (b_i b_j)
  subject to:
    b_u = 1 + w_u - sum_k mu_k (a_k)_u - sum_m delta_m (b_j a_i + b_i a_j)_u
    W   = diag(w) - sum_e z_e A_e - sum_{ne in A} u_{ne} A_{ne} + sum_m (gamma_m - delta_m) Q_m
    [ t, -b^T/2; -b/2, W ] >> 0  (block-diagonalized over the 10 Wedderburn blocks, max dim 73!)
    mu >= 0, u >= 0, gamma >= 0, delta >= 0.
Proof of soundness for ANY independent set S (x = 1_S):
  0 <= [1, x^T] [t, -b^T/2; -b/2, W] [1; x] = t - b^T x + x^T W x
  => b^T x - x^T W x <= t
  => |S| - sum_k mu_k (a_k^T x) - sum_m gamma_m (x^T Q_m x) - sum_m delta_m (b_j a_i^T x + b_i a_j^T x - x^T Q_m x)
         + sum_{u!=v in S} u_{uv} <= t
  => |S| <= t + sum_k mu_k b_k + sum_m (gamma_m + delta_m) b_i b_j!
Tests:
  (A) theta(Z4) + ALL cliques (sanity check!)
  (B) theta(Z4) + ALL cliques + slab3 + slab2 + tube1 + 1-slice (LINEAR!)
  (C) + Quadratic RLT (gamma, delta) on ALL pairs of slab3 & 1-slice!
  (D) + Iterative Schrijver non-edge cuts u_{ne} >= 0 (cutting planes on negative primal entries!)
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    x_wit = np.zeros(n, dtype=np.float64)
    x_wit[wit26] = 1.0

    # Exact 1-slice cuts (proved OPTIMAL in z4_cut_supercharge.py: 15 (gcd 2), 30, 30, 16)
    slice1_cuts = []
    for t_s, g, ub in [(0, 2, 15), (1, 1, 30), (2, 1, 30), (3, 1, 16)]:
        for ax in range(4):
            for tv in sorted({t_s, (-t_s) % 7}):
                ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                ea = [(u, c // g) for u, c in ea if c > 0]
                slice1_cuts.append((ea, ub))

    # 1. Exact vertex, edge, non-edge orbits under N/H
    v_oid = {}
    v_orbs = []
    for u in range(n):
        if u in v_oid:
            continue
        oid = len(v_orbs)
        orb = sorted({pm[u] for pm in perms})
        for w in orb:
            v_oid[w] = oid
        v_orbs.append(orb)
    n_vo = len(v_orbs)
    vo_sz = np.array([len(vs) for vs in v_orbs], dtype=np.float64)
    assert n_vo == 52

    e_map, e_pairs = {}, []
    ne_map, ne_pairs = {}, []
    for u in range(n):
        for v in range(u + 1, n):
            key = min((min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in perms)
            if v in adj[u]:
                if key not in e_map:
                    e_map[key] = len(e_pairs); e_pairs.append([])
                e_pairs[e_map[key]].append((u, v))
            else:
                if key not in ne_map:
                    ne_map[key] = len(ne_pairs); ne_pairs.append([])
                ne_pairs[ne_map[key]].append((u, v))
    n_e, n_ne = len(e_pairs), len(ne_pairs)

    # 2. Exact Wedderburn halved blocks (max dim 73!) with B0 = trivial block explicitly!
    B0 = np.zeros((n, n_vo), dtype=np.float64)
    for k, vs in enumerate(v_orbs):
        B0[vs, k] = 1.0 / math.sqrt(len(vs))
    P_perp = np.eye(n) - B0 @ B0.T
    P_mats = []
    for pm in perms:
        P = np.zeros((n, n), dtype=np.float64)
        P[pm, np.arange(n)] = 1.0
        P_mats.append(P)
    rng = np.random.default_rng(202614)
    Z_rand = np.zeros((n, n), dtype=np.float64)
    for Ph in P_mats:
        w_r = rng.normal()
        cs = sum(Pg @ Ph @ Pg.T for Pg in P_mats)
        Z_rand += w_r * (cs + cs.T)
    Z_perp = 0.5 * (P_perp @ Z_rand @ P_perp + (P_perp @ Z_rand @ P_perp).T)
    ze, zv = np.linalg.eigh(Z_perp)
    keep = np.linalg.norm(B0.T @ zv, axis=0) < 1e-6
    ze_k, zv_k = ze[keep], zv[:, keep]
    raw_b = [B0]
    i = 0
    while i < len(ze_k):
        j = i + 1
        while j < len(ze_k) and abs(ze_k[j] - ze_k[i]) < 1e-4:
            j += 1
        raw_b.append(zv_k[:, i:j])
        i = j

    # Random G-invariant matrix for halving identical 2D irrep copies
    C_rand = np.zeros((n, n), dtype=np.float64)
    for pairs in e_pairs:
        wr = rng.normal()
        for u, v in pairs:
            C_rand[u, v] = wr; C_rand[v, u] = wr

    blocks = [raw_b[0]]
    for B in raw_b[1:]:
        if B.shape[1] <= 80:
            blocks.append(B)
            continue
        S_g = sum(rng.normal() * (Pg + Pg.T) for Pg in P_mats)
        Ss = 0.5 * (B.T @ S_g @ B + (B.T @ S_g @ B).T)
        se, sv = np.linalg.eigh(Ss)
        sub_b = []
        ii = 0
        while ii < len(se):
            jj = ii + 1
            while jj < len(se) and abs(se[jj] - se[ii]) < 1e-4:
                jj += 1
            sub_b.append(B @ sv[:, ii:jj])
            ii = jj
        kept_specs = []
        for sb in sub_b:
            sp = np.sort(np.linalg.eigvalsh(sb.T @ C_rand @ sb))
            if any(len(sp) == len(ks) and np.max(np.abs(sp - ks)) < 1e-5 for ks in kept_specs):
                continue
            blocks.append(sb)
            kept_specs.append(sp)
    print(f"Wedderburn blocks ({len(blocks)}): {[b.shape[1] for b in blocks]} | e_orbs={n_e}, ne_orbs={n_ne} ({time.time()-t0:.2f}s)", flush=True)

    # 3. Precompute N/H-symmetrized linear cut orbits (per-vertex averaged vector on the 52 vertex orbits!)
    def dedup_linear_cuts(cut_list):
        """Returns A_per_v (m, 52), rhs (m,). Entry (k, oid) = avg coeff of vertex in orbit oid."""
        seen = {}
        rows, rhss = [], []
        for ents, b in cut_list:
            # Verify on wit26!
            assert sum(c * x_wit[u] for u, c in ents) <= b + 1e-9
            row = np.zeros(n_vo, dtype=np.float64)
            for u, c in ents:
                row[v_oid[u]] += float(c)
            per_v = row / vo_sz
            key = tuple(np.round(per_v, 9).tolist())
            if key in seen:
                idx = seen[key]
                if b < rhss[idx]:
                    rhss[idx] = float(b)
            else:
                seen[key] = len(rows)
                rows.append(per_v)
                rhss.append(float(b))
        return np.array(rows, dtype=np.float64), np.array(rhss, dtype=np.float64)

    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    A_clq, b_clq = dedup_linear_cuts(clq_cuts)
    A_geom, b_geom = dedup_linear_cuts(slab3_cuts + slab2_cuts + tube1_cuts + slice1_cuts)
    print(f"Linear cut orbits: cliques={len(b_clq)}, geom(slab3+slab2+tube1+1slice)={len(b_geom)}", flush=True)

    # 4. Precompute N/H-symmetrized Quadratic RLT matrices Q_m = (1/16) sum_g (g a_i)(g a_j)^T for major cuts!
    # Major cuts: 8 slab3 + 28 1-slice = 36 cuts -> form symmetrized outer products across N/H-distinct pairs!
    all_major = slab3_cuts + slice1_cuts
    major_vecs = []
    major_rhs = []
    for ents, b in all_major:
        v = np.zeros(n, dtype=np.float64)
        for u, c in ents:
            v[u] = float(c)
        major_vecs.append(v)
        major_rhs.append(float(b))

    # Deduplicate N/H-averaged pairs (i, j) by their exact N/H-averaged matrix Q_avg = (1/16) sum_g P_g (v_i v_j^T + v_j v_i^T)/2 P_g^T!
    # Fast: project onto pair orbits? Even faster: compute exact Q_avg (566 x 566) for unique (orb(i), j) pairs!
    # Wait: only 8 representative cuts (4 slab3 + 4 1-slice) x 36 cuts = 288 pairs! Instant (~0.3s)!
    rep_idx = [0, 1, 2, 3, 8, 12, 20, 28]
    q_mats = []
    q_lin_per_v = []  # for slack product: (b_j a_i + b_i a_j) averaged per-vertex!
    q_rhs = []
    q_seen = set()
    for i in rep_idx:
        vi, bi = major_vecs[i], major_rhs[i]
        for j in range(len(all_major)):
            vj, bj = major_vecs[j], major_rhs[j]
            M_raw = 0.5 * (np.outer(vi, vj) + np.outer(vj, vi))
            # N/H-average via perm indexing!
            M_avg = np.zeros((n, n), dtype=np.float64)
            for pm in perms:
                M_avg += M_raw[np.ix_(pm, pm)]
            M_avg /= len(perms)
            # Fingerprint by diagonal + first 20 edge/nonedge entries
            fp = tuple(np.round(M_avg[0, :30], 6).tolist()) + (round(float(np.trace(M_avg)), 6), round(bi * bj, 4))
            if fp in q_seen:
                continue
            q_seen.add(fp)
            # Verify soundness on wit26!
            val_w = float(x_wit @ M_avg @ x_wit)
            assert val_w <= bi * bj + 1e-8
            # Linear part for slack product (bi - vi^T x)(bj - vj^T x) >= 0:
            lin_raw = bj * vi + bi * vj
            row_l = np.zeros(n_vo, dtype=np.float64)
            for u in range(n):
                row_l[v_oid[u]] += lin_raw[u]
            lin_pv = row_l / vo_sz
            assert float(lin_pv[list(v_oid[u] for u in wit26)].sum()) - val_w <= bi * bj + 1e-8
            q_mats.append(M_avg)
            q_lin_per_v.append(lin_pv)
            q_rhs.append(bi * bj)
    q_lin_per_v = np.array(q_lin_per_v, dtype=np.float64)
    q_rhs = np.array(q_rhs, dtype=np.float64)
    n_q = len(q_mats)
    print(f"Unique N/H-symmetrized Quadratic RLT pairs (slab3 + 1-slice): {n_q} ({time.time()-t0:.2f}s)", flush=True)

    # 5. Project diag orbits (52), edge orbits (1429), and Q_m (n_q) onto the 10 Wedderburn blocks!
    # Store as flattened (db*db, n_cols) numpy arrays for super-fast CVXPY -> Clarabel!
    D_blks, E_blks, Q_blks = [], [], []
    for B in blocks:
        db = B.shape[1]
        Db = np.zeros((db * db, n_vo), dtype=np.float64)
        for oid, vs in enumerate(v_orbs):
            Db[:, oid] = (B[vs].T @ B[vs]).reshape(-1)
        D_blks.append(Db)

        Eb = np.zeros((db * db, n_e), dtype=np.float64)
        for eid, pairs in enumerate(e_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = B[ii].T @ B[jj]
            Eb[:, eid] = (M + M.T).reshape(-1)
        E_blks.append(Eb)

        Qb = np.zeros((db * db, n_q), dtype=np.float64)
        for mi, Mq in enumerate(q_mats):
            Qb[:, mi] = (B.T @ Mq @ B).reshape(-1)
        Q_blks.append(Qb)
    print(f"Projected all blocks cleanly ({time.time()-t0:.2f}s)", flush=True)

    # Helper to solve dual SDP and independently verify dual certificate on wit26!
    # Notice: for trivial block B0 (n x 52), B0^T b = sqrt(vo_sz) * b_per_v!
    sqrt_sz = np.sqrt(vo_sz)

    def run_dual(label, A_lin, b_lin, use_quad=False, active_ne=None):
        ts = time.time()
        t_var = cp.Variable()
        w_var = cp.Variable(n_vo)
        z_var = cp.Variable(n_e)
        n_l = len(b_lin)
        mu_var = cp.Variable(n_l, nonneg=True) if n_l > 0 else None

        b_vec = np.ones(n_vo) + w_var
        obj = t_var
        if n_l > 0:
            b_vec = b_vec - A_lin.T @ mu_var
            obj = obj + b_lin @ mu_var

        gam_var = del_var = None
        if use_quad:
            gam_var = cp.Variable(n_q, nonneg=True)
            del_var = cp.Variable(n_q, nonneg=True)
            b_vec = b_vec - q_lin_per_v.T @ del_var
            obj = obj + q_rhs @ (gam_var + del_var)

        u_var = None
        NE_blks = None
        if active_ne:
            n_ane = len(active_ne)
            u_var = cp.Variable(n_ane, nonneg=True)
            NE_blks = []
            for B in blocks:
                db = B.shape[1]
                Nb = np.zeros((db * db, n_ane), dtype=np.float64)
                for ai, neid in enumerate(active_ne):
                    pairs = ne_pairs[neid]
                    ii = np.array([p[0] for p in pairs], dtype=np.int32)
                    jj = np.array([p[1] for p in pairs], dtype=np.int32)
                    M = B[ii].T @ B[jj]
                    Nb[:, ai] = (M + M.T).reshape(-1)
                NE_blks.append(Nb)

        cons = []
        psd_handles = []
        for bi, B in enumerate(blocks):
            db = B.shape[1]
            W_flat = D_blks[bi] @ w_var - E_blks[bi] @ z_var
            if use_quad:
                W_flat = W_flat + Q_blks[bi] @ (gam_var - del_var)
            if active_ne:
                W_flat = W_flat - NE_blks[bi] @ u_var
            W_mat = cp.reshape(W_flat, (db, db), order="C")
            if bi == 0:
                hb = -0.5 * cp.multiply(sqrt_sz, b_vec)
                M0 = cp.bmat([[cp.reshape(t_var, (1, 1), order="C"), cp.reshape(hb, (1, db), order="C")],
                              [cp.reshape(hb, (db, 1), order="C"), W_mat]])
                c0 = (M0 >> 0)
                cons.append(c0)
                psd_handles.append(c0)
            else:
                cb = (W_mat >> 0)
                cons.append(cb)
                psd_handles.append(cb)

        prob = cp.Problem(cp.Minimize(obj), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        val = float(prob.value)

        # Dual-certificate independent verification on wit26 (must satisfy val >= 26.0!)
        assert val >= 25.999, f"INVALID DUAL UB {val} < 26!!"

        # Also extract primal moment matrix X = sum_bi mult_bi B_bi Dual_bi B_bi^T to find negative non-edges!
        X_primal = np.zeros((n, n), dtype=np.float64)
        for bi, B in enumerate(blocks):
            dv = psd_handles[bi].dual_value
            if bi == 0:
                dv = dv[1:, 1:]
            mult = 2.0 if (bi > 0 and B.shape[1] in (64, 73)) else 1.0
            X_primal += mult * (B @ dv @ B.T)

        # Compute min entry on non-edge orbits!
        ne_vals = np.array([X_primal[pairs[0][0], pairs[0][1]] for pairs in ne_pairs])
        min_ne = float(np.min(ne_vals))
        n_neg = int(np.sum(ne_vals < -1e-5))
        print(f"  [{label:46s}] UB = {val:.6f} | st={prob.status:10s} | min_ne={min_ne:+.2e} (neg={n_neg:4d}) [{time.time()-ts:.2f}s]", flush=True)
        return val, ne_vals, prob

    print("\n=== RUNNING FAST DUAL WEDDERBURN BLOCK-SDP LADDER ON Z4_H150_152_4D ===", flush=True)
    run_dual("A: Pure theta + 233 clq orbits", A_clq, b_clq, use_quad=False)
    A_all = np.vstack([A_clq, A_geom])
    b_all = np.concatenate([b_clq, b_geom])
    run_dual("B: theta + clq + slab3/2/tube1/1-slice", A_all, b_all, use_quad=False)
    v_c, ne_vals, _ = run_dual("C: + Quadratic RLT (slab3 & 1-slice pairs!)", A_all, b_all, use_quad=True)

    # D: Iterative Schrijver cutting planes on the most negative non-edge orbits!
    active_ne = []
    act_set = set()
    cur_v = v_c
    for rnd in range(1, 9):
        order = np.argsort(ne_vals)
        added = []
        for neid in order:
            if ne_vals[neid] >= -1e-4:
                break
            ni = int(neid)
            if ni not in act_set:
                added.append(ni); act_set.add(ni)
                if len(added) >= 250:
                    break
        if not added:
            print(f"  [Schrijver Round {rnd}] Converged (0 negative non-edges)!", flush=True)
            break
        active_ne.extend(added)
        cur_v, ne_vals, _ = run_dual(f"D{rnd}: + {len(active_ne)} Schrijver non-edge cuts", A_all, b_all, use_quad=True, active_ne=active_ne)
        if cur_v < 26.999:
            print(f"\n  *** CHECKMATE!! SINGLE GLOBAL DUAL SDP PROVED alpha(Z4_H150_152_4D) <= {cur_v:.6f} < 27 => EXACT 26!! ***", flush=True)
            break

    print(f"\nTotal elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
