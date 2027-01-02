#!/usr/bin/env python3
"""t3_wick_g27_cube_sync2.py — Move 152 Track 3 (Gate 0 Decisive G_27^{x3} Test on wick).

Memory-lean (CPU_INDIRECT, < 0.7 GiB RAM, <= 4 CPUs) solver for:
  1. Las_2^{card}(G_27^{x3}, k): M_2(y) >= 0 (195 blocks) + 92 exact cardinality eqs.
  2. Streaming exact evaluation of y_opt across ALL FOUR SyncNPA_2^{comm} block families:
     M2 (195 blks), B22 (195 blks), B211 (~190 blks), Std (M_{(k-1,1)} on full O_2).
  3. Optional Stage B/C solve if y_opt passes M2 but fails B22/B211/Std.
"""
from __future__ import annotations

import argparse
import gc
import json
import math
import os
import sys
import time
from itertools import permutations

import numpy as np
import scipy.sparse as sp
import scs

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from t3_gate0_g27_coupled_tracial import (
    PAIR_IDX,
    build_g27,
    build_wedderburn_v2,
    sig_to_indep_set_n,
)


def scs_tril(d: int):
    rows, cols = [], []
    for j in range(d):
        for i in range(j, d):
            rows.append(i)
            cols.append(j)
    r = np.array(rows, dtype=np.int32)
    c = np.array(cols, dtype=np.int32)
    sc = np.where(r == c, 1.0, math.sqrt(2.0))
    return r, c, sc


def make_family_lut(family: str, k_val: float) -> np.ndarray:
    lut = np.zeros(64, dtype=np.float64)
    for m in range(64):
        eq_ab = bool(m & 1)
        eq_ac = bool(m & 2)
        eq_ad = bool(m & 4)
        eq_bc = bool(m & 8)
        eq_bd = bool(m & 16)
        eq_cd = bool(m & 32)
        if family == "M2":
            lut[m] = 1.0
        elif not (eq_ab or eq_cd):
            if family == "Std":
                lut[m] = ((k_val - 1.0) if eq_ac else -1.0) / max(1.0, k_val)
            elif family == "B22":
                ov2 = (eq_ac and eq_bd) or (eq_ad and eq_bc)
                ov1 = (not ov2) and (eq_ac or eq_bd or eq_ad or eq_bc)
                if ov2:
                    val = (k_val - 2.0) * (k_val - 3.0)
                elif ov1:
                    val = -(k_val - 3.0)
                else:
                    val = 2.0
                lut[m] = val / max(1.0, k_val * k_val)
            elif family == "B211":
                if eq_ac and eq_bd:
                    val = k_val - 2.0
                elif eq_ad and eq_bc:
                    val = -(k_val - 2.0)
                elif eq_ac or eq_bd:
                    val = -1.0
                elif eq_ad or eq_bc:
                    val = 1.0
                else:
                    val = 0.0
                lut[m] = val / max(1.0, k_val)
    return lut


def sec_ok(family: str, s1: str, s2: str, s3: str) -> bool:
    neg = (1 if s1.endswith("-") else 0) + (1 if s2.endswith("-") else 0) + (1 if s3.endswith("-") else 0)
    all_D = (s1 == "D" and s2 == "D" and s3 == "D")
    has_I = (s1 in ("I+", "I-") or s2 in ("I+", "I-") or s3 in ("I+", "I-"))
    if family == "M2":
        return (neg % 2 == 0) and (all_D or has_I)
    if family == "Std":
        return has_I
    if family == "B22":
        return (neg % 2 == 0) and has_I
    if family == "B211":
        return (neg % 2 == 1) and has_I
    raise ValueError(family)


def build_g27_cube_orbits_and_card(sigs, orb_sizes):
    t0 = time.time()
    n_orb = len(sigs)
    N_tot = 27 ** 3
    las_map = {}
    las_list = []
    e1_l, e2_l, e3_l, v_l, mask_l = [], [], [], [], []

    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                edge = False
                for pi in range(6):
                    a, b, c = s1[pi], s2[pi], s3[pi]
                    if a != 2 and b != 2 and c != 2 and (a != 0 or b != 0 or c != 0):
                        edge = True
                        break
                if edge:
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                v = las_map.get(co)
                if v is None:
                    v = len(las_list)
                    las_map[co] = v
                    las_list.append(co)
                m_bits = 0
                for pi in range(6):
                    if s1[pi] == 0 and s2[pi] == 0 and s3[pi] == 0:
                        m_bits |= (1 << pi)
                perms = {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}
                for a, b, c in perms:
                    e1_l.append(a); e2_l.append(b); e3_l.append(c)
                    v_l.append(v); mask_l.append(m_bits)

    E1 = np.array(e1_l, dtype=np.int32)
    E2 = np.array(e2_l, dtype=np.int32)
    E3 = np.array(e3_l, dtype=np.int32)
    V_arr = np.array(v_l, dtype=np.int32)
    M_arr = np.array(mask_l, dtype=np.uint8)
    n_las = len(las_list)
    i1_v = las_map[(1,)]
    assert n_las == 5195

    V_cube = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
    M_cube = np.zeros((n_orb, n_orb, n_orb), dtype=np.uint8)
    V_cube[E1, E2, E3] = V_arr
    M_cube[E1, E2, E3] = M_arr

    os_f = orb_sizes.astype(np.float64)
    sig_to_e = {s: i for i, s in enumerate(sigs)}
    I6_cnt1 = np.zeros(n_orb)
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d_ in range(6):
                    s = (
                        0 if a == b else 2, 0 if a == c else 2, 0 if a == d_ else 2,
                        0 if b == c else 2, 0 if b == d_ else 2, 0 if c == d_ else 2,
                    )
                    I6_cnt1[sig_to_e[s]] += 1.0
    num_216 = np.bincount(V_arr, weights=I6_cnt1[E1] * I6_cnt1[E2] * I6_cnt1[E3], minlength=n_las)
    den_216 = np.bincount(V_arr, weights=os_f[E1] * os_f[E2] * os_f[E3], minlength=n_las)
    y_216 = num_216 / den_216
    assert abs(N_tot * y_216[i1_v] - 216.0) < 1e-11

    def sub_prefix(e1, e2, e3, keep_verts):
        ss = (sigs[e1], sigs[e2], sigs[e3])
        k_sub = len(keep_verts)
        def get_rel(t, u, v):
            if u == v: return 0
            if u > v: u, v = v, u
            return ss[t][PAIR_IDX.index((u, v))]
        best = None
        for vp in permutations(keep_verts):
            rows = tuple(
                sorted(
                    tuple(get_rel(t, vp[a], vp[b]) for a in range(k_sub) for b in range(a + 1, k_sub))
                    for t in range(3)
                )
            )
            if best is None or rows < best:
                best = rows
        return las_map[(k_sub, best)]

    ord_cnt_2, ord_cnt_3 = {}, {}
    trans_1to2, trans_2to3, trans_3to4 = {}, {}, {}
    w_tot = os_f[E1] * os_f[E2] * os_f[E3]

    for idx in np.nonzero((M_arr & 0b100111) == 0b100110)[0]:
        v = int(V_arr[idx]); cnt = float(w_tot[idx])
        trans_1to2[v] = trans_1to2.get(v, 0.0) + cnt
        ord_cnt_2[v] = ord_cnt_2.get(v, 0.0) + cnt

    pref2_cache = {}
    for idx in np.nonzero((M_arr & 0b001111) == 0b000100)[0]:
        e1, e2, e3 = int(E1[idx]), int(E2[idx]), int(E3[idx])
        key = tuple(sorted((e1, e2, e3)))
        u2 = pref2_cache.get(key)
        if u2 is None:
            u2 = sub_prefix(e1, e2, e3, (0, 1))
            pref2_cache[key] = u2
        v = int(V_arr[idx]); cnt = float(w_tot[idx])
        trans_2to3[(u2, v)] = trans_2to3.get((u2, v), 0.0) + cnt
        ord_cnt_3[v] = ord_cnt_3.get(v, 0.0) + cnt

    pref3_cache = {}
    for idx in np.nonzero(M_arr == 0)[0]:
        e1, e2, e3 = int(E1[idx]), int(E2[idx]), int(E3[idx])
        key = tuple(sorted((e1, e2, e3)))
        u3 = pref3_cache.get(key)
        if u3 is None:
            u3 = sub_prefix(e1, e2, e3, (0, 1, 2))
            pref3_cache[key] = u3
        v = int(V_arr[idx]); cnt = float(w_tot[idx])
        trans_3to4[(u3, v)] = trans_3to4.get((u3, v), 0.0) + cnt

    card_eqs = []
    card_eqs.append((0, None, {i1_v: float(N_tot)}))
    card_eqs.append((1, i1_v, {w: cnt / float(N_tot) for w, cnt in trans_1to2.items()}))
    by_u2 = {}
    for (u2, w), cnt in trans_2to3.items():
        by_u2.setdefault(u2, {})[w] = cnt / ord_cnt_2[u2]
    for u2 in sorted(ord_cnt_2):
        card_eqs.append((2, u2, by_u2.get(u2, {})))
    by_u3 = {}
    for (u3, w), cnt in trans_3to4.items():
        by_u3.setdefault(u3, {})[w] = cnt / ord_cnt_3[u3]
    for u3 in sorted(ord_cnt_3):
        card_eqs.append((3, u3, by_u3.get(u3, {})))
    assert len(card_eqs) == 92

    max_cerr = 0.0
    for m_ord, u_idx, w_dict in card_eqs:
        lhs = sum(mult * y_216[w] for w, mult in w_dict.items())
        rhs = (216.0 - m_ord) * (1.0 if u_idx is None else y_216[u_idx])
        max_cerr = max(max_cerr, abs(lhs - rhs))
    assert max_cerr < 1e-10
    print(
        f"[Step 1] Built 5,195 orbits, {len(E1):,} valid triples, 92 card eqs (I_6^3 err={max_cerr:.2e}) in {time.time()-t0:.2f}s",
        flush=True,
    )
    return {
        "n_las": n_las, "i1_v": i1_v, "las_map": las_map, "V_cube": V_cube, "M_cube": M_cube,
        "y_216": y_216, "card_eqs": card_eqs,
    }


def precompute_nz_per_c(classes, B1):
    n_cls = len(classes)
    n_orb = len(B1)
    nz_per_c = []
    for c in range(n_cls):
        mc = len(classes[c][1])
        Bc = np.array([B1[e][c] for e in range(n_orb)])
        d_ij = {}
        for i in range(mc):
            for j in range(mc):
                idx = np.nonzero(np.abs(Bc[:, i, j]) > 1e-13)[0]
                d_ij[(i, j)] = (idx.astype(np.int32), Bc[idx, i, j].astype(np.float64))
        nz_per_c.append(d_ij)
    return nz_per_c


def eval_family_streaming(family: str, y_vec: np.ndarray, kv: float, classes, nz_per_c, cube_data):
    """Stream-evaluate min_eig of y_vec across EVERY block of `family` at `kv` with ~10 MB RAM!"""
    t0 = time.time()
    n_cls = len(classes)
    V_cube = cube_data["V_cube"]
    M_cube = cube_data["M_cube"]
    i1_v = cube_data["i1_v"]
    las_map = cube_data["las_map"]
    lut = make_family_lut(family, kv)
    # Pre-evaluate scalar tensor W_cube[e1, e2, e3] = y_vec[V] * lut[M] (only 12 MB float64!)
    W_cube = np.zeros(V_cube.shape, dtype=np.float64)
    valid_m = V_cube >= 0
    W_cube[valid_m] = y_vec[V_cube[valid_m]] * lut[M_cube[valid_m]]

    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    s_to_rel = {"D": 0, "E+": 1, "I+": 2}

    n_blks = 0
    max_d = 0
    worst_eig = 1e9
    worst_ct = None
    worst_neg_count = 0

    for c1 in range(n_cls):
        m1 = classes[c1][1]
        nz1 = nz_per_c[c1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            nz2 = nz_per_c[c2]
            for c3 in range(c2, n_cls):
                m3 = classes[c3][1]
                act = [
                    (i1, i2, i3, m1[i1][0], m2[i2][0], m3[i3][0])
                    for i1 in range(len(m1))
                    for i2 in range(len(m2))
                    for i3 in range(len(m3))
                    if sec_ok(family, m1[i1][0], m2[i2][0], m3[i3][0])
                ]
                if not act:
                    continue
                n_blks += 1
                dm = len(act)
                max_d = max(max_d, dm)
                nz3 = nz_per_c[c3]
                M_b = np.zeros((dm, dm), dtype=np.float64)
                for q in range(dm):
                    j1, j2, j3 = act[q][0], act[q][1], act[q][2]
                    for p in range(q, dm):
                        i1, i2, i3 = act[p][0], act[p][1], act[p][2]
                        e1s, v1s = nz1[(i1, j1)]
                        if len(e1s) == 0: continue
                        e2s, v2s = nz2[(i2, j2)]
                        if len(e2s) == 0: continue
                        e3s, v3s = nz3[(i3, j3)]
                        if len(e3s) == 0: continue
                        subW = W_cube[np.ix_(e1s, e2s, e3s)]
                        # Fast 3-mode contraction: ((subW @ v3s) @ v2s) @ v1s!
                        val = float(v1s @ ((subW @ v3s) @ v2s))
                        M_b[p, q] = M_b[q, p] = val
                if family == "M2" and c1 == 0 and c2 == 0 and c3 == 0:
                    M_aug = np.zeros((dm + 1, dm + 1), dtype=np.float64)
                    M_aug[0, 0] = 1.0
                    M_aug[1:, 1:] = M_b
                    for p, (_, _, _, s1, s2, s3) in enumerate(act):
                        wt = math.sqrt(sz_sub[s1] * sz_sub[s2] * sz_sub[s3])
                        rels = tuple(sorted((s_to_rel[s1], s_to_rel[s2], s_to_rel[s3])))
                        v_ap = i1_v if rels == (0, 0, 0) else las_map[(2, tuple((r,) for r in rels))]
                        M_aug[0, p + 1] = M_aug[p + 1, 0] = wt * y_vec[v_ap]
                    M_eval = M_aug
                else:
                    M_eval = M_b
                ev0 = float(np.linalg.eigvalsh(M_eval)[0])
                if ev0 < -1e-9:
                    worst_neg_count += 1
                if ev0 < worst_eig:
                    worst_eig = ev0
                    worst_ct = (c1, c2, c3)
    print(
        f"    [Eval {family:4s} @ k={kv:.1f}] {n_blks} blks (max_d={max_d}): min_eig={worst_eig:+.4e} "
        f"(worst={worst_ct}, neg_blks={worst_neg_count}, {time.time()-t0:.2f}s)",
        flush=True,
    )
    return {"n_blks": n_blks, "max_d": max_d, "min_eig": worst_eig, "worst_ct": worst_ct, "neg_blks": worst_neg_count}


def solve_m2_card_feas(kv: float, classes, nz_per_c, cube_data, max_iters: int = 3000, time_limit: float = 300.0, eps: float = 1e-8):
    """Solve pure feasibility of Las_2^{card}(G_27^3, k): y >= 0, 92 card_eqs(k), M_2(y) >= 0 (c=0, NO t_col!)."""
    t0 = time.time()
    n_cls = len(classes)
    n_las = cube_data["n_las"]
    i1_v = cube_data["i1_v"]
    las_map = cube_data["las_map"]
    V_cube = cube_data["V_cube"]
    card_eqs = cube_data["card_eqs"]

    blk_specs = []
    for c1 in range(n_cls):
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            for c3 in range(c2, n_cls):
                m3 = classes[c3][1]
                act = [
                    (i1, i2, i3, m1[i1][0], m2[i2][0], m3[i3][0])
                    for i1 in range(len(m1))
                    for i2 in range(len(m2))
                    for i3 in range(len(m3))
                    if sec_ok("M2", m1[i1][0], m2[i2][0], m3[i3][0])
                ]
                if act:
                    blk_specs.append((c1, c2, c3, act))

    A_blocks = []
    b_blocks = []
    s_dims = []
    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    s_to_rel = {"D": 0, "E+": 1, "I+": 2}

    for c1, c2, c3, act in blk_specs:
        dm = len(act)
        is_triv = (c1 == 0 and c2 == 0 and c3 == 0)
        dm_out = dm + 1 if is_triv else dm
        m_svec = dm_out * (dm_out + 1) // 2
        shift = 1 if is_triv else 0

        def svec_pos(r_idx, c_idx):
            return c_idx * dm_out - (c_idx * (c_idx - 1)) // 2 + (r_idx - c_idx)

        nz1, nz2, nz3 = nz_per_c[c1], nz_per_c[c2], nz_per_c[c3]
        coo_r, coo_c, coo_v = [], [], []
        if is_triv:
            for p, (_, _, _, s1, s2, s3) in enumerate(act):
                wt = math.sqrt(sz_sub[s1] * sz_sub[s2] * sz_sub[s3])
                rels = tuple(sorted((s_to_rel[s1], s_to_rel[s2], s_to_rel[s3])))
                v_ap = i1_v if rels == (0, 0, 0) else las_map[(2, tuple((r,) for r in rels))]
                pos = svec_pos(p + 1, 0)
                coo_r.append(np.array([pos], dtype=np.int32))
                coo_c.append(np.array([v_ap], dtype=np.int32))
                coo_v.append(np.array([-wt * math.sqrt(2.0)], dtype=np.float64))

        for q in range(dm):
            j1, j2, j3 = act[q][0], act[q][1], act[q][2]
            for p in range(q, dm):
                i1, i2, i3 = act[p][0], act[p][1], act[p][2]
                e1s, v1s = nz1[(i1, j1)]
                if len(e1s) == 0: continue
                e2s, v2s = nz2[(i2, j2)]
                if len(e2s) == 0: continue
                e3s, v3s = nz3[(i3, j3)]
                if len(e3s) == 0: continue
                vc = V_cube[np.ix_(e1s, e2s, e3s)]
                mask = vc >= 0
                if not np.any(mask): continue
                vs = vc[mask]
                w3 = (v1s[:, None, None] * v2s[None, :, None] * v3s[None, None, :])[mask]
                u_vs, inv_u = np.unique(vs, return_inverse=True)
                agg = np.bincount(inv_u, weights=w3)
                nz_agg = np.abs(agg) > 1e-13
                if not np.any(nz_agg): continue
                u_vs = u_vs[nz_agg]; agg = agg[nz_agg]
                pos = svec_pos(p + shift, q + shift)
                sc_pq = 1.0 if p == q else math.sqrt(2.0)
                coo_r.append(np.full(len(u_vs), pos, dtype=np.int32))
                coo_c.append(u_vs.astype(np.int32))
                coo_v.append(-agg * sc_pq)

        A_b = sp.csc_matrix(
            (np.concatenate(coo_v), (np.concatenate(coo_r), np.concatenate(coo_c))),
            shape=(m_svec, n_las),
        ) if coo_r else sp.csc_matrix((m_svec, n_las))
        b_b = np.zeros(m_svec, dtype=np.float64)
        if is_triv:
            b_b[0] = 1.0
        A_blocks.append(A_b); b_blocks.append(b_b); s_dims.append(dm_out)

    n_eq = len(card_eqs)
    eq_r, eq_c, eq_v = [], [], []
    b_eq = np.zeros(n_eq, dtype=np.float64)
    for ri, (m_ord, u_idx, w_dict) in enumerate(card_eqs):
        sc_eq = max(1.0, kv - m_ord, max(w_dict.values()) if w_dict else 1.0)
        for w, mult in w_dict.items():
            eq_r.append(ri); eq_c.append(w); eq_v.append(mult / sc_eq)
        if u_idx is None:
            b_eq[ri] = (kv - m_ord) / sc_eq
        else:
            eq_r.append(ri); eq_c.append(u_idx); eq_v.append(-(kv - m_ord) / sc_eq)
    A_eq = sp.csc_matrix((eq_v, (eq_r, eq_c)), shape=(n_eq, n_las))

    col_sq = np.asarray(A_eq.power(2).sum(axis=0)).ravel()
    for Ab in A_blocks:
        col_sq += np.asarray(Ab.power(2).sum(axis=0)).ravel()
    col_scale = np.sqrt(np.maximum(col_sq, 1e-30))
    inv_sc = sp.diags(1.0 / col_scale, format="csc")

    A_tot = sp.vstack([A_eq @ inv_sc, sp.csc_matrix(-sp.eye(n_las, format="csc"))] + [Ab @ inv_sc for Ab in A_blocks], format="csc")
    b_tot = np.concatenate([b_eq, np.zeros(n_las)] + b_blocks)
    del A_blocks, b_blocks
    gc.collect()

    c_tot = np.zeros(n_las, dtype=np.float64)
    print(f"  [SCS QDLDL pure-feas] Las_2^card @ k={kv:.1f}: A={A_tot.shape}, nnz={A_tot.nnz:,} ({time.time()-t0:.1f}s build)", flush=True)

    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"z": n_eq, "l": n_las, "s": s_dims},
        eps_abs=eps,
        eps_rel=eps,
        eps_infeas=eps,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        acceleration_lookback=10,
        verbose=True,
    )
    st = sol["info"]["status"]
    iters = int(sol["info"]["iter"])
    res_pri = float(sol["info"]["res_pri"])
    res_dual = float(sol["info"]["res_dual"])
    x_opt = sol["x"]
    del A_tot
    gc.collect()

    if x_opt is None or "infeasible" in st.lower():
        print(f"  >>> [k={kv:.1f}] INFEASIBLE/NO_X: status={st}, iters={iters}, res_pri={res_pri:.3e}, res_dual={res_dual:.3e}", flush=True)
        return None, {
            "k": kv, "status": st, "iters": iters, "res_pri": res_pri, "res_dual": res_dual,
            "feasible": False, "elapsed_s": time.time() - t0,
        }

    y_opt = x_opt / col_scale
    min_y_raw = float(np.min(y_opt))

    # Exact affine projection onto A_eq_unscaled y = b_eq_unscaled (92 x 5195)!
    A_dense = np.zeros((n_eq, n_las), dtype=np.float64)
    b_dense = np.zeros(n_eq, dtype=np.float64)
    for ri, (m_ord, u_idx, w_dict) in enumerate(card_eqs):
        for w, mult in w_dict.items():
            A_dense[ri, w] = mult
        if u_idx is None:
            b_dense[ri] = kv - m_ord
        else:
            A_dense[ri, u_idx] -= (kv - m_ord)
    res_raw = A_dense @ y_opt - b_dense
    # Minimum-norm projection: y_proj = y_opt - A^T (A A^T)^{-1} (A y_opt - b)
    # Use pinv / lstsq on scaled rows for numerical precision
    row_n = np.linalg.norm(A_dense, axis=1)
    As = A_dense / row_n[:, None]
    rs = res_raw / row_n
    dy = As.T @ np.linalg.lstsq(As @ As.T, rs, rcond=1e-14)[0]
    y_proj = y_opt - dy
    card_err_raw = float(np.max(np.abs(res_raw)))
    card_err_proj = float(np.max(np.abs(A_dense @ y_proj - b_dense)))
    min_y_proj = float(np.min(y_proj))
    print(
        f"  >>> [k={kv:.1f}] status={st}, iters={iters}, res_pri={res_pri:.3e}, "
        f"min_y_raw={min_y_raw:+.3e}, min_y_proj={min_y_proj:+.3e}, "
        f"card_err(raw={card_err_raw:.2e}, proj={card_err_proj:.2e})",
        flush=True,
    )

    evals = {}
    for fam in ["M2", "B22", "B211", "Std"]:
        evals[fam] = eval_family_streaming(fam, y_proj, kv, classes, nz_per_c, cube_data)

    return y_proj, {
        "k": kv, "status": st, "iters": iters, "res_pri": res_pri, "res_dual": res_dual,
        "min_y_raw": min_y_raw, "min_y_proj": min_y_proj,
        "card_err_raw": card_err_raw, "card_err_proj": card_err_proj,
        "all4_evals": evals,
        "feasible": (evals["M2"]["min_eig"] > -1e-6 and min_y_proj > -1e-6 and card_err_proj < 1e-8),
        "all4_feasible": (
            min(evals[f]["min_eig"] for f in ["M2", "B22", "B211", "Std"]) > -1e-6
            and min_y_proj > -1e-6 and card_err_proj < 1e-8
        ),
        "elapsed_s": time.time() - t0,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--ks", type=str, default="344,354")
    ap.add_argument("--max-iters", type=int, default=3500)
    ap.add_argument("--time-limit", type=float, default=300.0)
    ap.add_argument("--eps", type=float, default=1e-8)
    args = ap.parse_args()

    t_start = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)
    cube_data = build_g27_cube_orbits_and_card(sigs, orb_sizes)
    nz_per_c = precompute_nz_per_c(classes, B1)

    print("\n=== AUDIT STREAMING EVALUATOR ON CLASSICAL I_6^3 (k=216) ===", flush=True)
    i216_audit = {}
    for fam in ["M2", "B22", "B211", "Std"]:
        r = eval_family_streaming(fam, cube_data["y_216"], 216.0, classes, nz_per_c, cube_data)
        assert r["min_eig"] > -1e-10, f"I_6^3 failed on {fam}: {r}"
        i216_audit[fam] = r

    ks = [float(x) for x in args.ks.split(",")]
    runs = []
    out_dir = os.path.dirname(os.path.abspath(args.out))
    for kv in ks:
        print(f"\n================ TESTING G_27^3 @ k = {kv:.1f} ================", flush=True)
        y_proj, res = solve_m2_card_feas(
            kv, classes, nz_per_c, cube_data, max_iters=args.max_iters, time_limit=args.time_limit, eps=args.eps
        )
        runs.append(res)
        if y_proj is not None:
            np.save(os.path.join(out_dir, f"y_g27cube_k{int(round(kv))}.npy"), y_proj)
        with open(args.out, "w") as f:
            json.dump({"elapsed_s": time.time() - t_start, "i216_audit": i216_audit, "runs": runs}, f, indent=2)

    print(f"\nALL DONE in {time.time()-t_start:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
