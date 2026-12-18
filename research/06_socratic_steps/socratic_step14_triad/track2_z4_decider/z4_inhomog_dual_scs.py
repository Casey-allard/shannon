#!/usr/bin/env python3
"""Step 14 Track 2A — Direct SCS 3.3.2 Inhomogeneous Dual Wedderburn Block-SDP on Z4_H150_152_4D!
Fixes Clarabel's rank-deficiency NumericalError by:
  1. Scaling EVERY cut by 1/rhs (and VRLT by 1/||col||_2) so all columns are O(1) well-conditioned!
  2. Solving with SCS 3.3.2 (exact lower-triangle column-major svec, immune to linearly dependent cuts!)
  3. Independently verifying EVERY dual bound rigorously via np.linalg.eigvalsh across ALL 10 PSD blocks!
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

import numpy as np
import scs
from scipy.sparse import csc_matrix, vstack as sp_vstack

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean
from z4_cut_supercharge import build_orb_pts_exact

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def verify_scs_svec_convention():
    """Verify SCS 3.3.2 cone['s'] uses lower-triangle column-major with sqrt(2) off-diags."""
    # min t s.t. [[t, -1], [-1, 1]] >> 0 => exact t = 1.0!
    # lower tri col-major: (0,0)=t, (1,0)=-sqrt(2), (1,1)=1
    A = csc_matrix(np.array([[-1.0], [0.0], [0.0]]))
    b = np.array([0.0, -math.sqrt(2.0), 1.0])
    c = np.array([1.0])
    sol = scs.solve({"A": A, "b": b, "c": c}, {"s": [2]}, verbose=False, eps_abs=1e-7, eps_rel=1e-7)
    assert abs(sol["x"][0] - 1.0) < 1e-5, f"SCS svec mismatch: {sol['x'][0]}"


def main():
    t0 = time.time()
    verify_scs_svec_convention()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    x_wit = np.zeros(n, dtype=np.float64)
    x_wit[wit26] = 1.0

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
    sqrt_sz = np.sqrt(vo_sz)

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

    # 2. Exact Wedderburn blocks (10 blocks, max dim 73)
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
        wr = rng.normal()
        cs = sum(Pg @ Ph @ Pg.T for Pg in P_mats)
        Z_rand += wr * (cs + cs.T)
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

    C_rand = np.zeros((n, n), dtype=np.float64)
    for pairs in e_pairs:
        wr = rng.normal()
        for u, v in pairs:
            C_rand[u, v] = wr; C_rand[v, u] = wr

    blocks = [raw_b[0]]
    block_mults = [1.0]
    for B in raw_b[1:]:
        if B.shape[1] <= 80:
            blocks.append(B); block_mults.append(1.0)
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
            blocks.append(sb); block_mults.append(2.0)
            kept_specs.append(sp)

    # 3. Lower-triangle column-major svec layout for SCS 3.3.2!
    s2 = math.sqrt(2.0)
    tril_meta = []  # (d_cone, lr, lc, sc, m_blk, is_b0)
    for bi, B in enumerate(blocks):
        d_c = B.shape[1] + (1 if bi == 0 else 0)
        lr, lc, sc = [], [], []
        for col in range(d_c):
            for row in range(col, d_c):
                lr.append(row); lc.append(col); sc.append(1.0 if row == col else s2)
        tril_meta.append((d_c, np.array(lr, dtype=np.int32), np.array(lc, dtype=np.int32), np.array(sc, dtype=np.float64), len(lr), bi == 0))
    tot_sv = sum(m[4] for m in tril_meta)
    blk_sl = []
    off = 0
    for m in tril_meta:
        blk_sl.append((off, off + m[4])); off += m[4]

    _, lr0, lc0, sc0, m0, _ = tril_meta[0]
    idx0_map = {(int(lr0[i]), int(lc0[i])): i for i in range(m0)}
    idx_apex = idx0_map[(0, 0)]
    idx_b0_col = np.array([idx0_map[(k + 1, 0)] for k in range(n_vo)], dtype=np.int32)
    b0_lr, b0_lc, b0_sc, b0_dst = [], [], [], []
    for c in range(n_vo):
        for r in range(c, n_vo):
            b0_lr.append(r); b0_lc.append(c); b0_sc.append(1.0 if r == c else s2); b0_dst.append(idx0_map[(r + 1, c + 1)])
    b0_lr = np.array(b0_lr, dtype=np.int32); b0_lc = np.array(b0_lc, dtype=np.int32)
    b0_sc = np.array(b0_sc, dtype=np.float64); b0_dst = np.array(b0_dst, dtype=np.int32)

    def mat_to_W_svec(M_full):
        out = np.zeros(tot_sv, dtype=np.float64)
        for bi, B in enumerate(blocks):
            Mb = B.T @ M_full @ B
            if bi == 0:
                out[b0_dst] = Mb[b0_lr, b0_lc] * b0_sc
            else:
                _, lr, lc, sc, _, _ = tril_meta[bi]
                s0, s1 = blk_sl[bi]
                out[s0:s1] = Mb[lr, lc] * sc
        return out

    b_psd_const = np.zeros(tot_sv, dtype=np.float64)
    b_psd_const[idx_b0_col] = -0.5 * s2 * sqrt_sz

    T_col = np.zeros((tot_sv, 1), dtype=np.float64)
    T_col[idx_apex, 0] = 1.0

    W_cols = np.zeros((tot_sv, n_vo), dtype=np.float64)
    for bi, B in enumerate(blocks):
        if bi == 0:
            for oid, vs in enumerate(v_orbs):
                M = B[vs].T @ B[vs]
                W_cols[b0_dst, oid] = M[b0_lr, b0_lc] * b0_sc
                W_cols[idx_b0_col[oid], oid] = -0.5 * s2 * sqrt_sz[oid]
        else:
            _, lr, lc, sc, _, _ = tril_meta[bi]
            s0, s1 = blk_sl[bi]
            for oid, vs in enumerate(v_orbs):
                M = B[vs].T @ B[vs]
                W_cols[s0:s1, oid] = M[lr, lc] * sc

    Z_cols = np.zeros((tot_sv, n_e), dtype=np.float64)
    for bi, B in enumerate(blocks):
        if bi == 0:
            for eid, pairs in enumerate(e_pairs):
                ii = np.array([p[0] for p in pairs], dtype=np.int32)
                jj = np.array([p[1] for p in pairs], dtype=np.int32)
                M = B[ii].T @ B[jj]; M += M.T
                Z_cols[b0_dst, eid] = -(M[b0_lr, b0_lc] * b0_sc)
        else:
            _, lr, lc, sc, _, _ = tril_meta[bi]
            s0, s1 = blk_sl[bi]
            for eid, pairs in enumerate(e_pairs):
                ii = np.array([p[0] for p in pairs], dtype=np.int32)
                jj = np.array([p[1] for p in pairs], dtype=np.int32)
                M = B[ii].T @ B[jj]; M += M.T
                Z_cols[s0:s1, eid] = -(M[lr, lc] * sc)

    # Normalized linear cuts (divide each cut by its RHS so ALL have RHS == 1.0!)
    def build_lin_cols_norm(cut_list):
        seen = {}
        rows = []
        for ents, b in cut_list:
            assert sum(c * x_wit[u] for u, c in ents) <= b + 1e-9
            row = np.zeros(n_vo, dtype=np.float64)
            for u, c in ents:
                row[v_oid[u]] += float(c) / float(b)
            pv = row / vo_sz
            key = tuple(np.round(pv, 9).tolist())
            if key not in seen:
                seen[key] = len(rows); rows.append(pv)
        A_pv = np.array(rows, dtype=np.float64)
        M_cols = np.zeros((tot_sv, len(rows)), dtype=np.float64)
        M_cols[idx_b0_col, :] = (0.5 * s2 * sqrt_sz)[:, None] * A_pv.T
        return M_cols, np.ones(len(rows), dtype=np.float64)

    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    CLQ_cols, clq_rhs = build_lin_cols_norm(clq_cuts)
    GEOM_cols, geom_rhs = build_lin_cols_norm(slab3_cuts + slab2_cuts + tube1_cuts + slice1_cuts)

    # Normalized Quadratic RLT (divide each by bi*bj so RHS == 1.0!)
    all_major = slab3_cuts + slice1_cuts
    major_vecs, major_rhs = [], []
    for ents, b in all_major:
        v = np.zeros(n, dtype=np.float64)
        for u, c in ents:
            v[u] = float(c)
        major_vecs.append(v); major_rhs.append(float(b))

    rep_idx = [0, 1, 2, 3, 8, 12, 20, 28]
    q_gam_l, q_del_l = [], []
    q_seen = set()
    for i in rep_idx:
        vi, bi = major_vecs[i], major_rhs[i]
        for j in range(len(all_major)):
            vj, bj = major_vecs[j], major_rhs[j]
            M_raw = 0.5 * (np.outer(vi, vj) + np.outer(vj, vi)) / (bi * bj)
            M_avg = np.zeros((n, n), dtype=np.float64)
            for pm in perms:
                M_avg += M_raw[np.ix_(pm, pm)]
            M_avg /= len(perms)
            fp = tuple(np.round(M_avg[0, :30], 6).tolist()) + (round(float(np.trace(M_avg)), 6),)
            if fp in q_seen:
                continue
            q_seen.add(fp)
            assert float(x_wit @ M_avg @ x_wit) <= 1.0 + 1e-8
            col_q = mat_to_W_svec(M_avg)
            q_gam_l.append(col_q)
            col_d = -col_q.copy()
            lin_raw = (vi / bi) + (vj / bj)
            row_l = np.zeros(n_vo, dtype=np.float64)
            for u in range(n):
                row_l[v_oid[u]] += lin_raw[u]
            lin_pv = row_l / vo_sz
            col_d[idx_b0_col] += 0.5 * s2 * sqrt_sz * lin_pv
            q_del_l.append(col_d)
    QGAM_cols = np.column_stack(q_gam_l)
    QDEL_cols = np.column_stack(q_del_l)
    q_rhs_ones = np.ones(QGAM_cols.shape[1], dtype=np.float64)

    # Normalized Vertex-RLT (divide each by bi so O(1)!)
    v_rlt_l = []
    for i in rep_idx:
        vi, bi = major_vecs[i], major_rhs[i]
        stab = [pm for pm in perms if np.allclose(vi[pm], vi)]
        seen_v = set()
        for v in range(n):
            if v in seen_v:
                continue
            for pm in stab:
                seen_v.add(pm[v])
            pvs = np.array([pm[v] for pm in perms], dtype=np.int32)
            A_g = np.zeros((16, n), dtype=np.float64)
            for gi, pm in enumerate(perms):
                A_g[gi, pm] = vi / bi
            col = np.zeros(tot_sv, dtype=np.float64)
            for bi_idx, B in enumerate(blocks):
                Ba = A_g @ B; Bv = B[pvs, :]
                Mb = (0.5 * (Ba.T @ Bv + Bv.T @ Ba) - 1.0 * (Bv.T @ Bv)) / 16.0
                if bi_idx == 0:
                    col[b0_dst] = Mb[b0_lr, b0_lc] * b0_sc
                else:
                    _, lr, lc, sc, _, _ = tril_meta[bi_idx]
                    s0, s1 = blk_sl[bi_idx]
                    col[s0:s1] = Mb[lr, lc] * sc
            v_rlt_l.append(col)
    VRLT_cols = np.column_stack(v_rlt_l)
    print(f"Setup complete ({time.time()-t0:.2f}s): tot_sv={tot_sv}, Q={QGAM_cols.shape[1]}, VRLT={VRLT_cols.shape[1]}", flush=True)

    def build_ne_cols(ne_ids):
        M_ne = np.zeros((tot_sv, len(ne_ids)), dtype=np.float64)
        for bi, B in enumerate(blocks):
            if bi == 0:
                for ai, neid in enumerate(ne_ids):
                    pairs = ne_pairs[neid]
                    ii = np.array([p[0] for p in pairs], dtype=np.int32)
                    jj = np.array([p[1] for p in pairs], dtype=np.int32)
                    M = B[ii].T @ B[jj]; M += M.T
                    M_ne[b0_dst, ai] = -(M[b0_lr, b0_lc] * b0_sc)
            else:
                _, lr, lc, sc, _, _ = tril_meta[bi]
                s0, s1 = blk_sl[bi]
                for ai, neid in enumerate(ne_ids):
                    pairs = ne_pairs[neid]
                    ii = np.array([p[0] for p in pairs], dtype=np.int32)
                    jj = np.array([p[1] for p in pairs], dtype=np.int32)
                    M = B[ii].T @ B[jj]; M += M.T
                    M_ne[s0:s1, ai] = -(M[lr, lc] * sc)
        return M_ne

    def solve_scs_stage(label, blocks_list, max_iters=8000):
        ts = time.time()
        M_all = np.hstack([b[0] for b in blocks_list])
        q_all = np.concatenate([b[1] for b in blocks_list])
        nn_idx = []
        off_x = 0
        for M_c, _, is_nn in blocks_list:
            nc = M_c.shape[1]
            if is_nn:
                nn_idx.extend(range(off_x, off_x + nc))
            off_x += nc
        nx = off_x
        n_nn = len(nn_idx)

        A_nn = csc_matrix((-np.ones(n_nn), (np.arange(n_nn), np.array(nn_idx, dtype=np.int32))), shape=(n_nn, nx))
        A_psd = csc_matrix(-M_all)
        A_tot = sp_vstack([A_nn, A_psd], format="csc")
        b_tot = np.concatenate([np.zeros(n_nn, dtype=np.float64), b_psd_const])
        cones = {"l": n_nn, "s": [m[0] for m in tril_meta]}

        sol = scs.solve({"A": A_tot, "b": b_tot, "c": q_all}, cones, verbose=False,
                        eps_abs=1e-5, eps_rel=1e-5, max_iters=max_iters)
        x_val = np.array(sol["x"], dtype=np.float64)
        for j in nn_idx:
            if x_val[j] < 0.0:
                x_val[j] = 0.0
        M_sv = b_psd_const + M_all @ x_val
        min_ev = 1e9
        for bi, (d_c, lr, lc, sc, _, _) in enumerate(tril_meta):
            s0, s1 = blk_sl[bi]
            Mb = np.zeros((d_c, d_c), dtype=np.float64)
            vals = M_sv[s0:s1] / sc
            Mb[lr, lc] = vals; Mb[lc, lr] = vals
            ev0 = float(np.linalg.eigvalsh(Mb)[0])
            if ev0 < min_ev:
                min_ev = ev0
        raw_obj = float(q_all @ x_val)
        safe_ub = raw_obj + max(0.0, -min_ev) * 567.0
        assert safe_ub >= 25.999, f"SOUNDNESS ERROR: safe_ub = {safe_ub} < 26!!"

        y_psd = np.array(sol["y"][n_nn:], dtype=np.float64)
        X_primal = np.zeros((n, n), dtype=np.float64)
        for bi, B in enumerate(blocks):
            d_c, lr, lc, sc, _, is_b0 = tril_meta[bi]
            s0, s1 = blk_sl[bi]
            Zb = np.zeros((d_c, d_c), dtype=np.float64)
            vals = y_psd[s0:s1] / sc
            Zb[lr, lc] = vals; Zb[lc, lr] = vals
            Z_sub = Zb[1:, 1:] if is_b0 else Zb
            X_primal += block_mults[bi] * (B @ Z_sub @ B.T)
        ne_vals = np.array([X_primal[pairs[0][0], pairs[0][1]] for pairs in ne_pairs])
        min_ne = float(np.min(ne_vals))
        n_neg = int(np.sum(ne_vals < -1e-4))
        print(f"  [{label:46s}] EXACT UB = {safe_ub:.5f} (raw={raw_obj:.5f}, min_ev={min_ev:+.1e}) | it={sol['info']['iter']:4d} | neg_ne={n_neg:4d} ({min_ne:+.2e}) [{time.time()-ts:.2f}s]", flush=True)
        return safe_ub, raw_obj, ne_vals

    print("\n=== DIRECT SCS 3.3.2 INHOMOGENEOUS DUAL WEDDERBURN BLOCK-SDP LADDER ===", flush=True)
    base_blks = [
        (T_col, np.array([1.0]), False),
        (W_cols, np.zeros(n_vo), False),
        (Z_cols, np.zeros(n_e), False),
    ]
    # Stage 1: theta + cliques + geom (LINEAR!)
    b2 = base_blks + [(CLQ_cols, clq_rhs, True), (GEOM_cols, geom_rhs, True)]
    solve_scs_stage("1. Inhomog theta + clq + slab3/2/tube1/1-sl", b2, max_iters=6000)
    # Stage 2: + 56 Quadratic RLT pairs (gamma + delta)
    b3 = b2 + [(QGAM_cols, q_rhs_ones, True), (QDEL_cols, q_rhs_ones, True)]
    solve_scs_stage("2. + 56 Quadratic RLT pairs (gamma+delta)", b3, max_iters=8000)
    # Stage 3: + 760 Vertex-RLT (ZERO RHS COST!)
    b4 = b3 + [(VRLT_cols, np.zeros(VRLT_cols.shape[1]), True)]
    ub4, raw4, ne_vals = solve_scs_stage("3. + 760 Vertex-RLT (slab3 & 1-slice x V!)", b4, max_iters=10000)

    # Stage 4: + Iterative Schrijver non-edge cuts!
    act_ne = []
    act_set = set()
    for rnd in range(1, 5):
        order = np.argsort(ne_vals)
        added = []
        for neid in order:
            if ne_vals[neid] >= -1e-4:
                break
            ni = int(neid)
            if ni not in act_set:
                added.append(ni); act_set.add(ni)
                if len(added) >= 400:
                    break
        if not added:
            break
        act_ne.extend(added)
        NE_c = build_ne_cols(act_ne)
        ub_s, raw_s, ne_vals = solve_scs_stage(f"4.{rnd}: + {len(act_ne)} Schrijver non-edge cuts", b4 + [(NE_c, np.zeros(len(act_ne)), True)], max_iters=12000)
        if ub_s < 26.999:
            print(f"\n  *** CHECKMATE!! SINGLE INHOMOGENEOUS DUAL SDP PROVED alpha(Z4) <= {ub_s:.6f} < 27 => EXACT 26!! ***", flush=True)
            break

    print(f"\nTotal elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
