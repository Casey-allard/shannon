#!/usr/bin/env python3
r"""
Phase 4B: CPU-Only Stab_{B_3} Midpoint-Fourier Las_2(C_7^3) + SA_3/SA_4 + Lifted 2^3-Clique Cuts.

Self-contained solver (zero imports from research/02_discovery_stages/stage23/, zero GPU usage) testing whether
fusing homogeneous Sherali-Adams monotonicity (SA_3, SA_4, SA_3-IE, SA_4-IE) and lifted
2^3-clique cuts (CLQ_2, CLQ_3, CLQ_4) onto Stab_{pm}(k)-trivial Midpoint-Fourier Las_2(C_7^3)
breaks pure Las_2's [34.10, 34.3753] plateau to achieve a zero-tolerance single-SDP certificate
CERT_UB < 34.0 (proving alpha(C_7^3) = 33).
"""
import itertools
import json
import math
import os
import time
from collections import defaultdict

# Set conservative default threads before numpy/scipy BLAS init (overridable via env)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
from ortools.sat.python import cp_model
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p4"
OUT_JSON = os.path.join(OUT_DIR, "p4b_las2_sa_c73_out.json")
CERT_NPZ = os.path.join(OUT_DIR, "p4b_las2_sa_c73_dual_cert.npz")

N = 343
D = 3
C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)
THETA_C7_3 = THETA_C7 ** 3


def build_c73_geometry():
    """Build Z_7^3 vertices, adjacency bitmasks, 2^3-cliques, and B_3 group action."""
    verts = list(itertools.product(range(7), repeat=3))
    v_arr = np.array(verts, dtype=np.int32)
    c_to_idx = {v: i for i, v in enumerate(verts)}
    neg_c_idx = [c_to_idx[tuple((-x) % 7 for x in v)] for v in verts]

    # Strict adjacency (u != v and L_inf_cyc(u, v) <= 1) and closed neighborhood
    adj_bits = [0] * N
    closed_bits = [0] * N
    non_adj_mask = np.ones((N, N), dtype=bool)  # True iff u == v or non-adjacent
    for i in range(N):
        ui = v_arr[i]
        emask = np.ones(N, dtype=bool)
        for ax in range(3):
            diff = (v_arr[:, ax] - ui[ax]) % 7
            emask &= (diff <= 1) | (diff == 6)
        c_bits = 0
        for j in np.nonzero(emask)[0].tolist():
            c_bits |= (1 << j)
        closed_bits[i] = c_bits
        adj_bits[i] = c_bits ^ (1 << i)
        emask[i] = False
        non_adj_mask[i] = ~emask

    # 343 maximal 2^3-cliques K_x = x + {0, 1}^3
    clq_verts = []
    clq_bits = []
    b_shifts = list(itertools.product((0, 1), repeat=3))
    for x in verts:
        vs = [c_to_idx[((x[0] + b[0]) % 7, (x[1] + b[1]) % 7, (x[2] + b[2]) % 7)] for b in b_shifts]
        vs.sort()
        bits = 0
        for u in vs:
            bits |= (1 << u)
        clq_verts.append(tuple(vs))
        clq_bits.append(bits)

    # B_3 = Z_2^3 x S_3 (order 48)
    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product((1, -1), repeat=3))
    B3 = [(p, s) for p in perms for s in signs]

    return {
        "verts": verts,
        "v_arr": v_arr,
        "c_to_idx": c_to_idx,
        "neg_c_idx": neg_c_idx,
        "adj_bits": adj_bits,
        "closed_bits": closed_bits,
        "non_adj_mask": non_adj_mask,
        "clq_verts": clq_verts,
        "clq_bits": clq_bits,
        "B3": B3,
    }


def canon_iset_fast(U_tup):
    """Canonical key of an independent set U_tup (tuple of 3-tuples in Z_7^3) under B_3 x Z_7^3."""
    sz = len(U_tup)
    if sz == 1:
        return (1,)
    if sz == 2:
        u0, u1 = U_tup
        diff = tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(3)))
        return (2, diff)
    best = None
    k = sz - 1
    for idx0 in range(sz):
        u0 = U_tup[idx0]
        shifted = [((U_tup[i][0] - u0[0]) % 7, (U_tup[i][1] - u0[1]) % 7, (U_tup[i][2] - u0[2]) % 7)
                   for i in range(sz) if i != idx0]
        for perm in itertools.permutations(shifted):
            cols = []
            for j in range(3):
                col1 = tuple(perm[r][j] for r in range(k))
                col2 = tuple((-perm[r][j]) % 7 for r in range(k))
                cols.append(col1 if col1 <= col2 else col2)
            cols.sort()
            cand = tuple(cols)
            if best is None or cand < best:
                best = cand
    return (sz, best)


def build_midpoint_las2_vid_d3(geom):
    """Build exact Midpoint-Fourier VID (159 x 159 x 343), all 22,671 orbit reps & exact orbit sizes."""
    t0 = time.time()
    verts = geom["verts"]
    v_arr = geom["v_arr"]
    c_to_idx = geom["c_to_idx"]
    neg_c_idx = geom["neg_c_idx"]
    non_adj_mask = geom["non_adj_mask"]
    B3 = geom["B3"]

    def is_adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))

    # Half-differences H_half (158 unordered pairs {-h, +h} with 2h notin N[0])
    h_list = []
    seen_h = set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        two_h = ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)
        if not is_adj((0, 0, 0), two_h):
            neg_h = ((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7)
            seen_h.add(h)
            seen_h.add(neg_h)
            h_list.append(h)
    m_h = len(h_list)
    n_st = 1 + m_h
    assert n_st == 159, f"Expected n_st=159, got {n_st}"

    Sa_list = [((0, 0, 0),)]
    for h in h_list:
        Sa_list.append((((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7), h))
    Sa_vidx = [[c_to_idx[v] for v in s] for s in Sa_list]

    canon_c_indices = [ci for ci in range(N) if ci <= neg_c_idx[ci]]
    canon_c_arr = np.array(canon_c_indices, dtype=np.int32)

    add_idx = np.empty((N, N), dtype=np.int32)
    for ci, c in enumerate(verts):
        shifted = (v_arr + np.array(c, dtype=np.int32)) % 7
        add_idx[ci] = shifted[:, 0] * 49 + shifted[:, 1] * 7 + shifted[:, 2]

    h_to_st = {(0, 0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7)] = 1 + hi

    bd_vperm = []
    bd_sperm = []
    for p, s in B3:
        vp = np.empty(N, dtype=np.int32)
        for ci, v in enumerate(verts):
            vp[ci] = c_to_idx[((s[0] * v[p[0]]) % 7, (s[1] * v[p[1]]) % 7, (s[2] * v[p[2]]) % 7)]
        sp_arr = np.empty(n_st, dtype=np.int32)
        sp_arr[0] = 0
        for hi, h in enumerate(h_list):
            nh = ((s[0] * h[p[0]]) % 7, (s[1] * h[p[1]]) % 7, (s[2] * h[p[2]]) % 7)
            sp_arr[1 + hi] = h_to_st[nh]
        bd_vperm.append(vp)
        bd_sperm.append(sp_arr)

    st_seen = [False] * n_st
    st_reps = []
    for a in range(n_st):
        if st_seen[a]:
            continue
        st_reps.append(a)
        for sp_arr in bd_sperm:
            st_seen[sp_arr[a]] = True

    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    var_map = {(1,): 0}
    var_sz = [1]
    var_rep = [((0, 0, 0),)]

    h_vid2 = np.empty(m_h, dtype=np.int32)
    for hi, h in enumerate(h_list):
        U2 = tuple(sorted([(0, 0, 0), ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)]))
        ck = canon_iset_fast(U2)
        if ck not in var_map:
            var_map[ck] = len(var_map)
            var_sz.append(2)
            var_rep.append(U2)
        h_vid2[hi] = var_map[ck]

    for a in st_reps:
        ok_v = np.ones(N, dtype=bool)
        for ui in Sa_vidx[a]:
            ok_v &= non_adj_mask[ui]
        Sa_t = Sa_list[a]
        for b in range(n_st):
            ok_c = np.ones(len(canon_c_arr), dtype=bool)
            for vi in Sa_vidx[b]:
                ok_c &= ok_v[add_idx[canon_c_arr, vi]]
            valid_cs = canon_c_arr[ok_c]
            Sb_t = Sa_list[b]
            for ci in valid_cs.tolist():
                c = verts[ci]
                U = set(Sa_t)
                for vb in Sb_t:
                    U.add(((c[0] + vb[0]) % 7, (c[1] + vb[1]) % 7, (c[2] + vb[2]) % 7))
                U_sorted = tuple(sorted(U))
                ck = canon_iset_fast(U_sorted)
                vid = var_map.get(ck)
                if vid is None:
                    vid = len(var_map)
                    var_map[ck] = vid
                    var_sz.append(ck[0])
                    var_rep.append(U_sorted)
                nci = neg_c_idx[ci]
                VID[a, b, ci] = vid
                VID[a, b, nci] = vid

    filled_a = set(st_reps)
    for gi in range(len(B3)):
        sp_arr = bd_sperm[gi]
        vp = bd_vperm[gi]
        for a0 in st_reps:
            a1 = int(sp_arr[a0])
            if a1 in filled_a:
                continue
            VID[a1][np.ix_(sp_arr, vp)] = VID[a0]
            filled_a.add(a1)
    assert len(filled_a) == n_st

    n_vars = len(var_map)
    cnt_by_sz = defaultdict(int)
    for s in var_sz:
        cnt_by_sz[s] += 1
    assert n_vars == 22671, f"Expected 22671 vars, got {n_vars}"
    assert cnt_by_sz[1] == 1 and cnt_by_sz[2] == 16

    # Compute exact orbit sizes |O(U)| = 343 * 48 / |Stab_{B_3 x Z_7^3}(U)| for every vid
    orb_size = np.empty(n_vars, dtype=np.int64)
    for vid, U in enumerate(var_rep):
        U_set = set(U)
        u0 = U[0]
        stab = 0
        for p, s in B3:
            gU = [((s[0] * u[p[0]]) % 7, (s[1] * u[p[1]]) % 7, (s[2] * u[p[2]]) % 7) for u in U]
            gu0 = gU[0]
            for target in U:
                t0 = (target[0] - gu0[0]) % 7
                t1 = (target[1] - gu0[1]) % 7
                t2 = (target[2] - gu0[2]) % 7
                if all(((v[0] + t0) % 7, (v[1] + t1) % 7, (v[2] + t2) % 7) in U_set for v in gU):
                    stab += 1
        assert (343 * 48) % stab == 0
        orb_size[vid] = (343 * 48) // stab

    # Frequency orbits modulo B_3
    k_orb_to_list = {}
    for ki, k in enumerate(verts):
        ck = tuple(sorted(min(x, (-x) % 7) for x in k))
        k_orb_to_list.setdefault(ck, []).append(ki)
    k_reps = []
    for ck in sorted(k_orb_to_list.keys()):
        k_indices = k_orb_to_list[ck]
        k_reps.append((verts[k_indices[0]], k_indices[0], len(k_indices), k_indices))
    assert len(k_reps) == 20

    print(
        f"[VID] Built n_vars={n_vars} (by_sz={dict(cnt_by_sz)}), k_orbs={len(k_reps)} in {time.time()-t0:.2f}s",
        flush=True,
    )
    return {
        "n_st": n_st,
        "n_vars": n_vars,
        "h_list": h_list,
        "h_to_st": h_to_st,
        "h_vid2": h_vid2,
        "VID": VID,
        "var_map": var_map,
        "var_sz": np.array(var_sz, dtype=np.int32),
        "var_rep": var_rep,
        "orb_size": orb_size,
        "canon_c_indices": canon_c_indices,
        "k_reps": k_reps,
    }


def build_stab_triv_blocks_d3(geom, data):
    """Build all 20 Stab_pm(k)-trivial blocks (dims 18..159) + 20 1-pt Fourier cols, verified < 1e-11."""
    t0 = time.time()
    verts = geom["verts"]
    neg_c = geom["neg_c_idx"]
    B3 = geom["B3"]
    n_st = data["n_st"]
    n_vars = data["n_vars"]
    h_list = data["h_list"]
    h_to_st = data["h_to_st"]
    h_vid2 = data["h_vid2"]
    VID = data["VID"]
    canon_c = data["canon_c_indices"]
    k_reps = data["k_reps"]
    sqN = math.sqrt(float(N))
    s2 = math.sqrt(2.0)

    VID_pad_canon = np.where(VID[:, :, canon_c] >= 0, VID[:, :, canon_c], n_vars).astype(np.int32)

    blocks_meta = []
    A_cols_list = []
    triv_z00_idx = None
    cur_off = 0

    for (k, _, _, _) in k_reps:
        neg_k = ((-k[0]) % 7, (-k[1]) % 7, (-k[2]) % 7)
        stab = []
        for pr, sg in B3:
            gk = ((sg[0] * k[pr[0]]) % 7, (sg[1] * k[pr[1]]) % 7, (sg[2] * k[pr[2]]) % 7)
            if gk == k or gk == neg_k:
                stab.append((pr, sg))

        st_orbs, seen_s = [], set()
        for a in range(n_st):
            if a in seen_s:
                continue
            h0 = (0, 0, 0) if a == 0 else h_list[a - 1]
            orb = sorted({h_to_st[((sg[0] * h0[pr[0]]) % 7, (sg[1] * h0[pr[1]]) % 7, (sg[2] * h0[pr[2]]) % 7)]
                          for pr, sg in stab})
            for u in orb:
                seen_s.add(u)
            st_orbs.append(orb)
        r_k = len(st_orbs)
        is_zero_k = (k == (0, 0, 0))
        dm = r_k + 1 if is_zero_k else r_k
        if is_zero_k:
            triv_z00_idx = cur_off

        cos_c = np.empty(len(canon_c), dtype=np.float64)
        for pos, ci in enumerate(canon_c):
            c = verts[ci]
            mc = 1.0 if ci == neg_c[ci] else 2.0
            dot = (k[0] * c[0] + k[1] * c[1] + k[2] * c[2]) % 7
            cos_c[pos] = mc * math.cos(2.0 * math.pi * dot / 7.0)

        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row)
                tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

        Ab = np.zeros((n_vars, m_blk), dtype=np.float64)
        shift = 1 if is_zero_k else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is_zero_k and cl == 0 and rw == 0:
                continue
            if is_zero_k and cl == 0 and rw >= 1:
                orb = st_orbs[rw - 1]
                coeff = scale[pos] * sqN / math.sqrt(float(len(orb)))
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2[a - 1])
                    Ab[vid, pos] += coeff
            else:
                orb1 = st_orbs[rw - shift]
                orb2 = st_orbs[cl - shift]
                vids_sub = VID_pad_canon[np.ix_(orb1, orb2)]
                wts_sub = np.broadcast_to(cos_c[None, None, :], vids_sub.shape)
                col_v = np.bincount(vids_sub.ravel(), weights=wts_sub.ravel(), minlength=n_vars + 1)[:n_vars]
                Ab[:, pos] = col_v * (scale[pos] / math.sqrt(float(len(orb1) * len(orb2))))

        blocks_meta.append({
            "k": k, "dm": dm, "m_blk": m_blk, "off0": cur_off, "off1": cur_off + m_blk,
            "tril_r": tril_r, "tril_c": tril_c, "scale": scale, "st_orbs": st_orbs, "is_zero_k": is_zero_k,
        })
        A_cols_list.append(sp.csc_matrix(Ab))
        cur_off += m_blk

    # Verify ALL 20 blocks against direct Q_k^T M_k(y_rand) Q_k to < 1e-11
    rng = np.random.default_rng(123)
    y_test = rng.uniform(0.0, 0.01, size=n_vars)
    y_pad = np.append(y_test, 0.0)
    max_blk_err = 0.0
    for bi, bm in enumerate(blocks_meta):
        k = bm["k"]
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0]+k[1]*verts[ci][1]+k[2]*verts[ci][2])%7)/7.0)
            for ci in canon_c
        ])
        Mk_full = np.tensordot(y_pad[VID_pad_canon], cos_c, axes=([2], [0]))
        st_orbs = bm["st_orbs"]
        r_k = len(st_orbs)
        Qk = np.zeros((n_st, r_k), dtype=np.float64)
        for oi, orb in enumerate(st_orbs):
            Qk[orb, oi] = 1.0 / math.sqrt(float(len(orb)))
        M_ref_vv = Qk.T @ Mk_full @ Qk
        if bm["is_zero_k"]:
            v_ap = np.concatenate([[sqN * y_test[0]], sqN * y_test[h_vid2]])
            vr = Qk.T @ v_ap
            M_ref = np.zeros((r_k + 1, r_k + 1), dtype=np.float64)
            M_ref[0, 0] = 1.0; M_ref[0, 1:] = vr; M_ref[1:, 0] = vr; M_ref[1:, 1:] = M_ref_vv
        else:
            M_ref = M_ref_vv
        sv = A_cols_list[bi].T @ y_test
        if bm["is_zero_k"]:
            sv[0] += 1.0
        M_got = np.zeros((bm["dm"], bm["dm"]), dtype=np.float64)
        vals = sv / bm["scale"]
        M_got[bm["tril_r"], bm["tril_c"]] = vals
        M_got[bm["tril_c"], bm["tril_r"]] = vals
        err = float(np.max(np.abs(M_ref - M_got)))
        max_blk_err = max(max_blk_err, err)
        assert err < 1e-11, f"Block {k} verification failed: err={err}"

    # 20 1-point Fourier inequalities hat{y}(k) >= 0
    VID_00_canon = np.where(VID[0, 0, canon_c] >= 0, VID[0, 0, canon_c], n_vars).astype(np.int32)
    A_1pt = np.zeros((n_vars, len(k_reps)), dtype=np.float64)
    for bi, (kt, _, _, _) in enumerate(k_reps):
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((kt[0]*verts[ci][0]+kt[1]*verts[ci][1]+kt[2]*verts[ci][2])%7)/7.0)
            for ci in canon_c
        ])
        A_1pt[:, bi] = np.bincount(VID_00_canon, weights=cos_c, minlength=n_vars + 1)[:n_vars]

    A_Z_csr = sp.hstack(A_cols_list, format="csr")
    A_1pt_csr = sp.csr_matrix(A_1pt)
    print(
        f"[StabBlocks] Built 20 blocks (nx_z={cur_off}, dims={[b['dm'] for b in blocks_meta]}, "
        f"max_err={max_blk_err:.2e}) in {time.time()-t0:.2f}s",
        flush=True,
    )
    return {
        "nx_z": cur_off,
        "triv_z00_idx": triv_z00_idx,
        "blocks_meta": blocks_meta,
        "A_Z_csr": A_Z_csr,
        "A_1pt_csr": A_1pt_csr,
    }


def rows_to_csc_and_meta(n_vars, unique_rows_dict):
    """Convert {sparse_key: witness_meta} into CSC matrix (n_vars, n_cuts) + aligned witness list."""
    rows_indptr = [0]
    rows_indices = []
    rows_data = []
    meta_list = []
    for key, meta in unique_rows_dict.items():
        for vid, val in key:
            rows_indices.append(vid)
            rows_data.append(float(val))
        rows_indptr.append(len(rows_indices))
        meta_list.append(meta)
    n_cuts = len(meta_list)
    if n_cuts == 0:
        return sp.csc_matrix((n_vars, 0), dtype=np.float64), []
    mat = sp.csc_matrix(
        (np.array(rows_data, dtype=np.float64),
         np.array(rows_indices, dtype=np.int32),
         np.array(rows_indptr, dtype=np.int32)),
        shape=(n_vars, n_cuts),
    )
    return mat, meta_list


def build_cut_families(geom, data):
    """Build exact deduplicated sparse cut families CLQ_2, SA_3, SA_3-IE, CLQ_3, SA_4, CLQ_4."""
    t0 = time.time()
    verts = geom["verts"]
    c_to_idx = geom["c_to_idx"]
    closed_bits = geom["closed_bits"]
    clq_bits = geom["clq_bits"]
    ALL_MASK = (1 << N) - 1

    var_map = data["var_map"]
    var_sz = data["var_sz"]
    var_rep = data["var_rep"]
    n_vars = data["n_vars"]

    def bits_to_vidx_list(bits):
        out = []
        while bits:
            lsb = bits & -bits
            out.append(lsb.bit_length() - 1)
            bits ^= lsb
        return out

    def row_dict_to_key(rd):
        return tuple(sorted((k, v) for k, v in rd.items() if v != 0))

    # Pre-collect orbit reps by size
    vids_sz2 = [v for v in range(n_vars) if var_sz[v] == 2]
    vids_sz3 = [v for v in range(n_vars) if var_sz[v] == 3]
    vids_sz4 = [v for v in range(n_vars) if var_sz[v] == 4]

    fams = {}

    # 1. CLQ_2: |T| = 1, T = {(0,0,0)}, |W| >= 2
    d_clq2 = {}
    T1 = ((0, 0, 0),)
    ok1 = ALL_MASK ^ closed_bits[0]
    for xi in range(N):
        w_bits = clq_bits[xi] & ok1
        if w_bits.bit_count() >= 2:
            rd = defaultdict(int)
            rd[0] += 1
            for wi in bits_to_vidx_list(w_bits):
                U2 = tuple(sorted((T1[0], verts[wi])))
                rd[var_map[canon_iset_fast(U2)]] -= 1
            key = row_dict_to_key(rd)
            if key not in d_clq2:
                d_clq2[key] = ("CLQ_2", (0,), (xi,))
    fams["CLQ_2"] = rows_to_csc_and_meta(n_vars, d_clq2)

    # 2. SA_3: |T_2| = 2 -> |T_3| = 3
    d_sa3 = {}
    for vid3 in vids_sz3:
        U3 = var_rep[vid3]
        U3_idx = tuple(c_to_idx[u] for u in U3)
        for drop in range(3):
            T2 = tuple(U3[i] for i in range(3) if i != drop)
            vid2 = var_map[canon_iset_fast(T2)]
            key = ((vid2, 1), (vid3, -1)) if vid2 < vid3 else ((vid3, -1), (vid2, 1))
            if key not in d_sa3:
                d_sa3[key] = ("SA_3", tuple(c_to_idx[u] for u in T2), U3_idx)
    fams["SA_3"] = rows_to_csc_and_meta(n_vars, d_sa3)

    # 3. SA_3-IE: |T| = 1, T = {0}, non-adjacent {u, v} outside N[0]
    d_sa3ie = {}
    ok1_list = bits_to_vidx_list(ok1)
    # Precompute vid2 for each u in ok1_list
    u_to_vid2 = {ui: var_map[canon_iset_fast(tuple(sorted(((0, 0, 0), verts[ui]))))] for ui in ok1_list}
    for i, ui in enumerate(ok1_list):
        u_non_adj = ok1 & ~closed_bits[ui]
        # Only vi > ui
        rem = u_non_adj >> (ui + 1)
        pos = ui + 1
        while rem:
            lsb = rem & -rem
            vi = pos + (lsb.bit_length() - 1)
            rem ^= lsb
            U3 = tuple(sorted(((0, 0, 0), verts[ui], verts[vi])))
            vid3 = var_map[canon_iset_fast(U3)]
            rd = defaultdict(int)
            rd[0] += 1
            rd[u_to_vid2[ui]] -= 1
            rd[u_to_vid2[vi]] -= 1
            rd[vid3] += 1
            key = row_dict_to_key(rd)
            if key not in d_sa3ie:
                d_sa3ie[key] = ("SA_3_IE", (0,), (ui, vi))
    fams["SA_3_IE"] = rows_to_csc_and_meta(n_vars, d_sa3ie)

    # 4. CLQ_3: |T| = 2, |W| >= 2
    d_clq3 = {}
    for vid2 in vids_sz2:
        T2 = var_rep[vid2]
        t_idx = tuple(c_to_idx[u] for u in T2)
        ok2 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]])
        for xi in range(N):
            w_bits = clq_bits[xi] & ok2
            if w_bits.bit_count() >= 2:
                rd = defaultdict(int)
                rd[vid2] += 1
                for wi in bits_to_vidx_list(w_bits):
                    U3 = tuple(sorted(T2 + (verts[wi],)))
                    rd[var_map[canon_iset_fast(U3)]] -= 1
                key = row_dict_to_key(rd)
                if key not in d_clq3:
                    d_clq3[key] = ("CLQ_3", t_idx, (xi,))
    fams["CLQ_3"] = rows_to_csc_and_meta(n_vars, d_clq3)

    # 5. SA_4: |T_3| = 3 -> |T_4| = 4
    d_sa4 = {}
    for vid4 in vids_sz4:
        U4 = var_rep[vid4]
        U4_idx = tuple(c_to_idx[u] for u in U4)
        for drop in range(4):
            T3 = tuple(U4[i] for i in range(4) if i != drop)
            vid3 = var_map[canon_iset_fast(T3)]
            key = ((vid3, 1), (vid4, -1)) if vid3 < vid4 else ((vid4, -1), (vid3, 1))
            if key not in d_sa4:
                d_sa4[key] = ("SA_4", tuple(c_to_idx[u] for u in T3), U4_idx)
    fams["SA_4"] = rows_to_csc_and_meta(n_vars, d_sa4)

    # 6. CLQ_4: |T| = 3, |W| >= 2
    t_c4 = time.time()
    d_clq4 = {}
    for vid3 in vids_sz3:
        T3 = var_rep[vid3]
        t_idx = tuple(c_to_idx[u] for u in T3)
        ok3 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]] | closed_bits[t_idx[2]])
        # Cache vid4 for each valid w in ok3 for this T3 (at most ~270 vertices, huge speedup!)
        w_to_vid4 = {}
        for xi in range(N):
            w_bits = clq_bits[xi] & ok3
            if w_bits.bit_count() >= 2:
                rd = defaultdict(int)
                rd[vid3] += 1
                for wi in bits_to_vidx_list(w_bits):
                    v4 = w_to_vid4.get(wi)
                    if v4 is None:
                        U4 = tuple(sorted(T3 + (verts[wi],)))
                        v4 = var_map[canon_iset_fast(U4)]
                        w_to_vid4[wi] = v4
                    rd[v4] -= 1
                key = row_dict_to_key(rd)
                if key not in d_clq4:
                    d_clq4[key] = ("CLQ_4", t_idx, (xi,))
    fams["CLQ_4"] = rows_to_csc_and_meta(n_vars, d_clq4)

    summary = {k: (m.shape[1], int(m.nnz)) for k, (m, _) in fams.items()}
    print(f"[Cuts] Built all 6 families in {time.time()-t0:.2f}s (CLQ_4 {time.time()-t_c4:.2f}s): {summary}", flush=True)
    return fams


def screen_violated_sa4_ie(geom, data, y_vec, max_keep=20000, tol=-1e-6):
    """Screen SA_4-IE cuts (|T|=2, non-adj {u,v} outside N[T_2]) using Stab_{B_3}(T_2) on u."""
    t0 = time.time()
    verts = geom["verts"]
    c_to_idx = geom["c_to_idx"]
    closed_bits = geom["closed_bits"]
    B3 = geom["B3"]
    ALL_MASK = (1 << N) - 1
    var_map = data["var_map"]
    var_sz = data["var_sz"]
    var_rep = data["var_rep"]
    n_vars = data["n_vars"]

    def bits_to_vidx_list(bits):
        out = []
        while bits:
            lsb = bits & -bits
            out.append(lsb.bit_length() - 1)
            bits ^= lsb
        return out

    vids_sz2 = [v for v in range(n_vars) if var_sz[v] == 2]
    viol_dict = {}  # key -> (viol_val, meta)
    min_val = 1e9
    n_viol_total = 0

    for vid2 in vids_sz2:
        T2 = var_rep[vid2]
        T2_set = set(T2)
        t_idx = tuple(c_to_idx[u] for u in T2)
        y_t2 = float(y_vec[vid2])
        ok2 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]])
        ok2_list = bits_to_vidx_list(ok2)

        # Stabilizer of T2 in B_3 x Z_7^3 (as vertex maps)
        stab_maps = []
        for p, s in B3:
            gT = [((s[0] * u[p[0]]) % 7, (s[1] * u[p[1]]) % 7, (s[2] * u[p[2]]) % 7) for u in T2]
            for tgt in T2:
                sh = ((tgt[0] - gT[0][0]) % 7, (tgt[1] - gT[0][1]) % 7, (tgt[2] - gT[0][2]) % 7)
                if ((gT[1][0] + sh[0]) % 7, (gT[1][1] + sh[1]) % 7, (gT[1][2] + sh[2]) % 7) in T2_set:
                    stab_maps.append((p, s, sh))

        # Orbit reps of u in ok2_list under stab_maps
        seen_u = set()
        u_reps = []
        for ui in ok2_list:
            if ui in seen_u:
                continue
            u_reps.append(ui)
            u = verts[ui]
            for p, s, sh in stab_maps:
                nu = ((s[0] * u[p[0]] + sh[0]) % 7, (s[1] * u[p[1]] + sh[1]) % 7, (s[2] * u[p[2]] + sh[2]) % 7)
                seen_u.add(c_to_idx[nu])

        # Precompute vid3 for all w in ok2_list
        w_to_vid3 = {wi: var_map[canon_iset_fast(tuple(sorted(T2 + (verts[wi],))))] for wi in ok2_list}

        for ui in u_reps:
            v3u = w_to_vid3[ui]
            y_u = float(y_vec[v3u])
            # Quick lower bound: y_t2 - y_u - y_v + y_4 >= y_t2 - y_u - y_v; only check if y_t2 - y_u < y_v_max?
            rem = ok2 & ~closed_bits[ui]
            u_v = verts[ui]
            while rem:
                lsb = rem & -rem
                vi = lsb.bit_length() - 1
                rem ^= lsb
                v3v = w_to_vid3[vi]
                # Fast pre-filter: since y_4 >= 0, if y_t2 - y_u - y_v >= tol, cannot be violated!
                if y_t2 - y_u - float(y_vec[v3v]) >= tol:
                    continue
                U4 = tuple(sorted(T2 + (u_v, verts[vi])))
                v4 = var_map[canon_iset_fast(U4)]
                val = y_t2 - y_u - float(y_vec[v3v]) + float(y_vec[v4])
                if val < min_val:
                    min_val = val
                if val < tol:
                    n_viol_total += 1
                    rd = defaultdict(int)
                    rd[vid2] += 1
                    rd[v3u] -= 1
                    rd[v3v] -= 1
                    rd[v4] += 1
                    key = tuple(sorted((k, v) for k, v in rd.items() if v != 0))
                    if key not in viol_dict:
                        viol_dict[key] = (val, ("SA_4_IE", t_idx, (ui, vi)))

    items = sorted(viol_dict.items(), key=lambda kv: kv[1][0])[:max_keep]
    kept_dict = {k: v[1] for k, v in items}
    mat, meta = rows_to_csc_and_meta(n_vars, kept_dict)
    print(
        f"[SA_4_IE screen] min_val={min_val:+.3e}, raw_viol={n_viol_total}, unique_viol={len(viol_dict)}, "
        f"kept={len(meta)} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return mat, meta, min_val, len(viol_dict)


def build_witness_33_and_random_is(geom):
    """Build exact 33-IS of C_7^3 via CP-SAT on W_L + 15 random maximal independent sets."""
    verts = geom["verts"]
    c_to_idx = geom["c_to_idx"]
    adj_bits = geom["adj_bits"]

    # W_L inside C_7^3 (125v, alpha = 33)
    M_L = ((1, 3, 6), (6, 1, 3), (3, 6, 1))
    wl_idx = [
        i for i, p in enumerate(verts)
        if all((M_L[r][0] * p[0] + M_L[r][1] * p[1] + M_L[r][2] * p[2]) % 7 in (0, 1, 2, 5, 6) for r in range(3))
    ]
    assert len(wl_idx) == 125
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{k}") for k in range(len(wl_idx))]
    for a in range(len(wl_idx)):
        ua = wl_idx[a]
        for b in range(a + 1, len(wl_idx)):
            ub = wl_idx[b]
            if (adj_bits[ua] >> ub) & 1:
                m.Add(x[a] + x[b] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    S33 = [wl_idx[k] for k in range(len(wl_idx)) if s.Value(x[k]) == 1]
    assert len(S33) == 33
    for u in S33:
        for v in S33:
            assert not ((adj_bits[u] >> v) & 1), f"Edge in S33: {u}-{v}"

    # 15 random greedy maximal independent sets
    rng = np.random.default_rng(20261208)
    rand_sets = []
    for _ in range(15):
        order = rng.permutation(N).tolist()
        sel = []
        used = 0
        for u in order:
            if not ((used >> u) & 1):
                sel.append(u)
                used |= (1 << u) | adj_bits[u]
        for u in sel:
            for v in sel:
                assert not ((adj_bits[u] >> v) & 1)
        rand_sets.append(sel)

    return S33, rand_sets


def moment_vector_of_iset(geom, data, S_idx):
    """Exact B_3 x Z_7^3-averaged moment vector y_S in R^{22671} of an independent set S_idx."""
    verts = geom["verts"]
    var_map = data["var_map"]
    orb_size = data["orb_size"]
    n_vars = data["n_vars"]

    S_v = sorted(verts[i] for i in S_idx)
    m = len(S_v)
    counts = np.zeros(n_vars, dtype=np.int64)
    counts[0] = m

    for i in range(m):
        u0 = S_v[i]
        for j in range(i + 1, m):
            u1 = S_v[j]
            counts[var_map[canon_iset_fast((u0, u1))]] += 1
            for k in range(j + 1, m):
                u2 = S_v[k]
                counts[var_map[canon_iset_fast((u0, u1, u2))]] += 1
                for l in range(k + 1, m):
                    u3 = S_v[l]
                    counts[var_map[canon_iset_fast((u0, u1, u2, u3))]] += 1

    return counts.astype(np.float64) / orb_size.astype(np.float64)


def run_soundness_gate(geom, data, stab_pkg, fams):
    """Mandatory soundness gate on S33 + 15 random independent sets before any optimization."""
    t0 = time.time()
    S33, rand_sets = build_witness_33_and_random_is(geom)
    all_sets = [("S33", S33)] + [(f"rand_{i}", s) for i, s in enumerate(rand_sets)]

    A_Z_T = stab_pkg["A_Z_csr"].T.tocsr()
    A_1pt_T = stab_pkg["A_1pt_csr"].T.tocsr()
    blocks_meta = stab_pkg["blocks_meta"]
    fam_T = {name: mat.T.tocsr() for name, (mat, _) in fams.items()}

    min_eig_all = 1e9
    min_1pt_all = 1e9
    min_cut_by_fam = {name: 1e9 for name in fams}
    y_S33 = None

    for label, S in all_sets:
        yS = moment_vector_of_iset(geom, data, S)
        if label == "S33":
            y_S33 = yS
        assert abs(yS[0] - len(S) / float(N)) < 1e-14
        assert float(np.min(yS)) >= -1e-15
        assert float(np.max(yS)) <= yS[0] + 1e-15

        # Check M_b(yS) >= 0 on all 20 blocks
        sv = A_Z_T @ yS
        for bm in blocks_meta:
            M = np.zeros((bm["dm"], bm["dm"]), dtype=np.float64)
            vals = sv[bm["off0"]:bm["off1"]] / bm["scale"]
            if bm["is_zero_k"]:
                vals = vals.copy()
                vals[0] += 1.0
            M[bm["tril_r"], bm["tril_c"]] = vals
            M[bm["tril_c"], bm["tril_r"]] = vals
            ev_min = float(np.linalg.eigvalsh(M)[0])
            if ev_min < min_eig_all:
                min_eig_all = ev_min
            assert ev_min >= -1e-12, f"PSD fail on {label} block {bm['k']}: {ev_min}"

        m1 = float(np.min(A_1pt_T @ yS))
        if m1 < min_1pt_all:
            min_1pt_all = m1
        assert m1 >= -1e-12, f"1pt fail on {label}: {m1}"

        for name, FT in fam_T.items():
            mc = float(np.min(FT @ yS))
            if mc < min_cut_by_fam[name]:
                min_cut_by_fam[name] = mc
            assert mc >= -1e-13, f"Cut fail on {label} fam {name}: {mc}"

    print(
        f"[SOUNDNESS GATE PASS ({time.time()-t0:.2f}s)] 16 independent sets (incl. S33): "
        f"min_eig={min_eig_all:+.2e}, min_1pt={min_1pt_all:+.2e}, "
        f"min_cuts={ {k: f'{v:+.2e}' for k, v in min_cut_by_fam.items()} }",
        flush=True,
    )
    return S33, y_S33


def solve_lbfgs_cert(stab_pkg, cut_specs, M_target, y_init=None,
                     beta_sched=((100.0, 800), (300.0, 1200), (900.0, 1800), (2000.0, 2000)),
                     maxcor=30, tag="run", y_S33=None):
    """
    Scale-matched Log-Sum-Exp L-BFGS-B spectral dual certifier.
    cut_specs: list of (name, A_csc, scale_s, weight_w_per_cut, meta_list)
    """
    t0 = time.time()
    n_vars = stab_pkg["A_Z_csr"].shape[0]
    nx_z = stab_pkg["nx_z"]
    triv_z00_idx = stab_pkg["triv_z00_idx"]
    blocks_meta = stab_pkg["blocks_meta"]

    # Assemble combined linear cut matrix: [A_1pt, cut_0, cut_1, ...]
    lin_mats = [stab_pkg["A_1pt_csr"]]
    lin_s = [np.ones(stab_pkg["A_1pt_csr"].shape[1], dtype=np.float64)]
    lin_w = [np.ones(stab_pkg["A_1pt_csr"].shape[1], dtype=np.float64)]
    fam_slices = [("1pt", 0, stab_pkg["A_1pt_csr"].shape[1])]
    cur_c = stab_pkg["A_1pt_csr"].shape[1]

    for name, mat_csc, s_val, w_val, _ in cut_specs:
        nc = mat_csc.shape[1]
        if nc == 0:
            continue
        lin_mats.append(mat_csc)
        lin_s.append(np.full(nc, float(s_val), dtype=np.float64))
        lin_w.append(np.full(nc, float(w_val), dtype=np.float64))
        fam_slices.append((name, cur_c, cur_c + nc))
        cur_c += nc

    A_lin_csr = sp.hstack(lin_mats, format="csr")
    A_lin_T_csr = A_lin_csr.T.tocsr()
    A_Z_csr = stab_pkg["A_Z_csr"]
    A_Z_T_csr = A_Z_csr.T.tocsr()

    s_vec = np.concatenate(lin_s)
    w_vec = np.concatenate(lin_w)
    log_w_vec = np.log(w_vec)
    n_lin = len(s_vec)

    blk_info = [
        (bm["off0"], bm["off1"], bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["is_zero_k"], bm["k"])
        for bm in blocks_meta
    ]

    y0_val = float(M_target) / float(N)
    if y_init is None:
        u = np.zeros(n_vars - 1, dtype=np.float64)
        u[:16] = 0.20 * y0_val
    else:
        u = np.clip(y_init[1:], 0.0, y0_val)
    bounds = [(0.0, y0_val)] * (n_vars - 1)

    best_cert = float("inf")
    best_pkg = None
    y_cur = np.empty(n_vars, dtype=np.float64)
    y_cur[0] = y0_val
    y_cur[1:] = u

    def eval_fg(y_vec, beta):
        sv_z = A_Z_T_csr @ y_vec
        h_lin = A_lin_T_csr @ y_vec
        sh_neg = -s_vec * h_lin  # scaled negative slack

        # Stabilization shift: max over all eigenvalues and scaled cuts (shifted by log_w/beta)
        w_max = float(np.max(sh_neg + log_w_vec / beta))
        eig_data = []
        for s0, s1, dm, tr, tc, sc, is_z0, k in blk_info:
            M = np.zeros((dm, dm), dtype=np.float64)
            vals = sv_z[s0:s1] / sc
            if is_z0:
                vals = vals.copy()
                vals[0] += 1.0
            M[tr, tc] = vals
            M[tc, tr] = vals
            ev, V = np.linalg.eigh(M)
            neg_ev = -ev
            if neg_ev[0] > w_max:
                w_max = float(neg_ev[0])
            eig_data.append((s0, s1, tr, tc, sc, neg_ev, V))

        exp_lin = np.exp(beta * (sh_neg - w_max) + log_w_vec)
        S = float(np.sum(exp_lin))
        exp_blks = []
        for item in eig_data:
            ex = np.exp(beta * (item[5] - w_max))
            S += float(np.sum(ex))
            exp_blks.append(ex)

        fval = w_max + math.log(S) / beta
        inv_S = 1.0 / S

        x_z = np.empty(nx_z, dtype=np.float64)
        for (s0, s1, tr, tc, sc, neg_ev, V), ex in zip(eig_data, exp_blks):
            p = ex * inv_S
            Zb = (V * p) @ V.T
            x_z[s0:s1] = Zb[tr, tc] * sc
        lam_lin = (exp_lin * inv_S) * s_vec

        g_all = (A_Z_csr @ x_z) + (A_lin_csr @ lam_lin)
        return fval, -g_all[1:], x_z, lam_lin, g_all, w_max

    for beta, maxit in beta_sched:
        tb = time.time()

        def fg(u_vec):
            yv = np.empty(n_vars, dtype=np.float64)
            yv[0] = y0_val
            yv[1:] = u_vec
            fv, gu, _, _, _, _ = eval_fg(yv, beta)
            return fv, gu

        res = minimize(
            fg, u, jac=True, method="L-BFGS-B", bounds=bounds,
            options={"maxiter": maxit, "ftol": 1e-14, "gtol": 1e-10, "maxcor": maxcor},
        )
        u = res.x
        y_cur = np.empty(n_vars, dtype=np.float64)
        y_cur[0] = y0_val
        y_cur[1:] = u
        fval, _, x_z, lam_lin, _, w_max = eval_fg(y_cur, beta)

        # Strict PSD projection for zero-tolerance certification
        x_z_cert = np.empty_like(x_z)
        Z_list = []
        for s0, s1, dm, tr, tc, sc, is_z0, k in blk_info:
            Zb = np.zeros((dm, dm), dtype=np.float64)
            vals = x_z[s0:s1] / sc
            Zb[tr, tc] = vals
            Zb[tc, tr] = vals
            ev, V = np.linalg.eigh(Zb)
            Zb_psd = (V * np.maximum(ev, 0.0)) @ V.T
            Z_list.append(Zb_psd)
            x_z_cert[s0:s1] = Zb_psd[tr, tc] * sc
        lam_cert = np.maximum(lam_lin, 0.0)

        g_cert = (A_Z_csr @ x_z_cert) + (A_lin_csr @ lam_cert)
        Z0_00 = float(x_z_cert[triv_z00_idx])
        g0 = float(g_cert[0])
        sum_g_pos = float(np.sum(np.maximum(g_cert[1:], 0.0)))
        fw_gap = float(np.sum(y0_val * np.maximum(g_cert[1:], 0.0) - u * g_cert[1:]))
        lam_val = -Z0_00 - float(np.dot(y_cur, g_cert))
        denom = -(g0 + sum_g_pos)
        cert_ub = (float(N) * Z0_00 / denom) if denom > 1e-12 else float("inf")
        raw_ub = (float(N) * Z0_00 / (-g0)) if -g0 > 1e-12 else float("inf")

        # Sanity check against S33 witness
        s33_ip = float(Z0_00 + np.dot(g_cert, y_S33)) if y_S33 is not None else 0.0
        assert s33_ip >= -1e-10, f"CRITICAL SOUNDNESS BUG: Z00 + <g, y_S33> = {s33_ip} < 0!"

        # Dual mass breakdown by cut family (sum of lam / s)
        mass_by_fam = {}
        for fname, c0, c1 in fam_slices:
            mass_by_fam[fname] = round(float(np.sum(lam_cert[c0:c1] / s_vec[c0:c1])), 5)

        print(
            f"  [{tag} M={M_target:.2f} b={beta:6.0f}] nit={res.nit:4d} ({time.time()-tb:5.1f}s) | "
            f"Lam={lam_val:+.3e} FW={fw_gap:.2e} | raw={raw_ub:8.5f} | CERT={cert_ub:9.5f} | "
            f"S33_ip={s33_ip:+.2e} | mass={mass_by_fam}",
            flush=True,
        )

        if cert_ub < best_cert:
            best_cert = cert_ub
            best_pkg = {
                "tag": tag,
                "M_target": M_target,
                "beta": beta,
                "w_max": w_max,
                "Lam": lam_val,
                "FW": fw_gap,
                "Z0_00": Z0_00,
                "g0": g0,
                "sum_g_pos": sum_g_pos,
                "raw_ub": raw_ub,
                "cert_ub": cert_ub,
                "proves_alpha_eq_33": bool(cert_ub < 34.0),
                "s33_ip": s33_ip,
                "mass_by_fam": mass_by_fam,
                "Z_list": Z_list,
                "lam_cert": lam_cert,
                "fam_slices": fam_slices,
                "y_cur": y_cur.copy(),
                "elapsed_s": round(time.time() - t0, 2),
            }

        # Early exit if clearly feasible at high beta (no negative violation)
        if beta >= 800.0 and lam_val < -1e-4 and raw_ub < M_target - 0.5:
            pass
        if beta >= 900.0 and w_max < 1e-6 and lam_val < 1e-6:
            print(f"    -> M={M_target:.2f} appears FEASIBLE (w_max={w_max:.2e}, Lam={lam_val:.2e}), stopping beta climb.", flush=True)
            break

    return best_pkg, y_cur


def save_certificate_npz(path, stab_pkg, best_pkg, cut_specs, lam_thresh=1e-12):
    """Save zero-tolerance dual certificate including exact geometric witnesses for all active cuts."""
    sd = {
        "ks": np.array([bm["k"] for bm in stab_pkg["blocks_meta"]], dtype=np.int32),
        "cert_ub": np.array([best_pkg["cert_ub"]], dtype=np.float64),
        "raw_ub": np.array([best_pkg["raw_ub"]], dtype=np.float64),
        "M_target": np.array([best_pkg["M_target"]], dtype=np.float64),
        "beta": np.array([best_pkg["beta"]], dtype=np.float64),
    }
    for bi, Zb in enumerate(best_pkg["Z_list"]):
        sd[f"Z_{bi}"] = Zb

    lam_all = best_pkg["lam_cert"]
    n_1pt = stab_pkg["A_1pt_csr"].shape[1]
    sd["lam_1pt"] = lam_all[:n_1pt]

    # Collect active linear cuts with lam > lam_thresh
    act_indptr = [0]
    act_indices = []
    act_data = []
    act_lam = []
    act_type = []
    act_T = []
    act_extra = []

    cur_off = n_1pt
    for name, mat_csc, _, _, meta_list in cut_specs:
        nc = mat_csc.shape[1]
        if nc == 0:
            continue
        sub_lam = lam_all[cur_off:cur_off + nc]
        act_cols = np.nonzero(sub_lam > lam_thresh)[0].tolist()
        for ci in act_cols:
            c0, c1 = int(mat_csc.indptr[ci]), int(mat_csc.indptr[ci + 1])
            act_indices.extend(mat_csc.indices[c0:c1].tolist())
            act_data.extend(mat_csc.data[c0:c1].tolist())
            act_indptr.append(len(act_indices))
            act_lam.append(float(sub_lam[ci]))
            ctype, T_idx, ex_idx = meta_list[ci]
            act_type.append(ctype)
            # Pad T_idx to length 3 (-1 padded) and ex_idx to length 4 (-1 padded)
            act_T.append(list(T_idx) + [-1] * (3 - len(T_idx)))
            act_extra.append(list(ex_idx) + [-1] * (4 - len(ex_idx)))
        cur_off += nc

    sd["cut_indptr"] = np.array(act_indptr, dtype=np.int32)
    sd["cut_indices"] = np.array(act_indices, dtype=np.int32)
    sd["cut_data"] = np.array(act_data, dtype=np.float64)
    sd["lam_cuts"] = np.array(act_lam, dtype=np.float64)
    sd["cut_type"] = np.array(act_type, dtype="U16")
    sd["cut_T"] = np.array(act_T, dtype=np.int32) if act_T else np.zeros((0, 3), dtype=np.int32)
    sd["cut_extra"] = np.array(act_extra, dtype=np.int32) if act_extra else np.zeros((0, 4), dtype=np.int32)

    np.savez_compressed(path, **sd)
    print(
        f"[Saved Cert] {path}: CERT_UB={best_pkg['cert_ub']:.6f}, active_cuts={len(act_lam)} "
        f"(dropped <= {lam_thresh:.0e})",
        flush=True,
    )


def strip_pkg(pkg):
    if pkg is None:
        return None
    drop = {"Z_list", "lam_cert", "y_cur", "fam_slices"}
    return {k: v for k, v in pkg.items() if k not in drop}


def main():
    t_all = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    print("=== PHASE 4B: Stab_{B_3} Midpoint-Fourier Las_2(C_7^3) + SA_3/SA_4 + CLQ_2..4 ===", flush=True)

    geom = build_c73_geometry()
    data = build_midpoint_las2_vid_d3(geom)
    stab_pkg = build_stab_triv_blocks_d3(geom, data)
    fams = build_cut_families(geom, data)
    S33, y_S33 = run_soundness_gate(geom, data, stab_pkg, fams)

    out = {
        "n_vars": data["n_vars"],
        "nx_z": stab_pkg["nx_z"],
        "cut_counts": {k: {"n_cuts": int(m.shape[1]), "nnz": int(m.nnz)} for k, (m, _) in fams.items()},
        "stages": {},
    }

    def save_json():
        out["elapsed_total_s"] = round(time.time() - t_all, 2)
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    # =========================================================================
    # STAGE A: Baseline Pure Stab_{B_3} Las_2(C_7^3) + Diagnostic Violation Scan
    # =========================================================================
    print("\n=== STAGE A: Baseline Pure Stab_{B_3} Las_2(C_7^3) (M = 34.4) ===", flush=True)
    pkg_A, y_pure = solve_lbfgs_cert(
        stab_pkg, [], M_target=34.4, y_init=None,
        beta_sched=((100.0, 800), (300.0, 1200), (800.0, 1600), (1500.0, 1800)),
        tag="StageA_pure", y_S33=y_S33,
    )
    out["stages"]["stage_A_pure"] = strip_pkg(pkg_A)

    # Diagnostic Violation Scan on y_pure
    diag_viol = {}
    print("\n--- Diagnostic Cut-Violation Scan on y_pure (Stage A) ---", flush=True)
    for name, (mat_csc, _) in fams.items():
        vals = mat_csc.T @ y_pure
        n_v = int(np.sum(vals < -1e-6))
        mv = float(np.min(vals))
        diag_viol[name] = {"min_val": mv, "n_viol_1e-6": n_v, "n_total": int(mat_csc.shape[1])}
        print(f"  {name:10s}: min={mv:+.4e}, viol(< -1e-6)={n_v:6d} / {mat_csc.shape[1]}", flush=True)
    _, _, sa4ie_min, sa4ie_nviol = screen_violated_sa4_ie(geom, data, y_pure, max_keep=1, tol=-1e-6)
    diag_viol["SA_4_IE"] = {"min_val": sa4ie_min, "n_viol_unique_1e-6": sa4ie_nviol}
    out["diag_viol_on_y_pure"] = diag_viol
    save_json()

    global_best = pkg_A
    global_best_cuts = []

    def maybe_update_best(pkg, cut_specs):
        nonlocal global_best, global_best_cuts
        if pkg is not None and pkg["cert_ub"] < global_best["cert_ub"]:
            global_best = pkg
            global_best_cuts = cut_specs
            save_certificate_npz(CERT_NPZ, stab_pkg, global_best, global_best_cuts)

    # Helper to construct scaled cut specs
    SCALE_MAP = {
        "CLQ_2": 25.0,
        "SA_3_IE": 25.0,
        "SA_3": 250.0,
        "CLQ_3": 250.0,
        "SA_4": 2500.0,
        "CLQ_4": 2500.0,
        "SA_4_IE": 250.0,
    }

    def make_specs(names):
        specs = []
        for nm in names:
            mat, meta = fams[nm]
            nc = mat.shape[1]
            if nc > 0:
                specs.append((nm, mat, SCALE_MAP[nm], 1.0 / float(nc), meta))
        return specs

    # =========================================================================
    # STAGE B: Level-3 Fusion (Las_2 + CLQ_2 + SA_3 + SA_3_IE + CLQ_3)
    # =========================================================================
    print("\n=== STAGE B: Level-3 Fusion (CLQ_2 + SA_3 + SA_3_IE + CLQ_3) ===", flush=True)
    specs_B = make_specs(["CLQ_2", "SA_3", "SA_3_IE", "CLQ_3"])
    out["stages"]["stage_B"] = {}
    y_warm = y_pure
    best_B = None
    for M_tgt in [34.4, 34.0, 33.7, 33.4]:
        pkg, y_warm = solve_lbfgs_cert(
            stab_pkg, specs_B, M_target=M_tgt, y_init=y_warm,
            beta_sched=((100.0, 900), (300.0, 1400), (900.0, 1800), (2000.0, 2000)),
            tag="StageB_L3", y_S33=y_S33,
        )
        out["stages"]["stage_B"][f"M{M_tgt:.2f}"] = strip_pkg(pkg)
        if pkg is not None and (best_B is None or pkg["cert_ub"] < best_B["cert_ub"]):
            best_B = pkg
        maybe_update_best(pkg, specs_B)
        save_json()
        # Stop descending M if M_tgt appears feasible (Lam <= 0 and w_max < 1e-5)
        if pkg is not None and pkg["w_max"] < 1e-5 and pkg["Lam"] < 1e-5:
            print(f"  [Stage B] M={M_tgt:.2f} feasible -> stopping M descent.", flush=True)
            break

    # Sub-ablation if Stage B broke 34.0 (or got raw_ub < 34.0): test SA_3 alone vs CLQ_3 alone at M=34.0
    if best_B is not None and best_B["raw_ub"] < 34.0:
        print("\n=== STAGE B SUB-ABLATION (SA_3 alone vs CLQ_3 alone at M = 34.0) ===", flush=True)
        out["stages"]["stage_B_ablation"] = {}
        for sub_name, sub_list in [("SA_3_only", ["SA_3"]), ("CLQ_3_only", ["CLQ_3"]), ("CLQ_2_3_only", ["CLQ_2", "CLQ_3"])]:
            sp_sub = make_specs(sub_list)
            pkg_sub, _ = solve_lbfgs_cert(
                stab_pkg, sp_sub, M_target=34.0, y_init=y_pure,
                beta_sched=((100.0, 700), (400.0, 1000), (1200.0, 1200)),
                tag=f"Abl_{sub_name}", y_S33=y_S33,
            )
            out["stages"]["stage_B_ablation"][sub_name] = strip_pkg(pkg_sub)
            save_json()

    # =========================================================================
    # STAGE C: Level-4 Fusion (+ SA_4 + CLQ_4, plus violated SA_4_IE if >= 33.95)
    # =========================================================================
    print("\n=== STAGE C: Level-4 Fusion (+ SA_4 + CLQ_4) ===", flush=True)
    specs_C = make_specs(["CLQ_2", "SA_3", "SA_3_IE", "CLQ_3", "SA_4", "CLQ_4"])
    out["stages"]["stage_C"] = {}
    # Pick M sweep based on Stage B result
    if best_B is not None and best_B["raw_ub"] < 33.8:
        M_list_C = [33.8, 33.5, 33.2]
    else:
        M_list_C = [34.2, 33.8, 33.5]

    y_warm_C = y_warm
    best_C = None
    for M_tgt in M_list_C:
        pkg, y_warm_C = solve_lbfgs_cert(
            stab_pkg, specs_C, M_target=M_tgt, y_init=y_warm_C,
            beta_sched=((100.0, 900), (300.0, 1400), (900.0, 1800), (2000.0, 2000)),
            tag="StageC_L4", y_S33=y_S33,
        )
        out["stages"]["stage_C"][f"M{M_tgt:.2f}"] = strip_pkg(pkg)
        if pkg is not None and (best_C is None or pkg["cert_ub"] < best_C["cert_ub"]):
            best_C = pkg
        maybe_update_best(pkg, specs_C)
        save_json()
        if pkg is not None and pkg["w_max"] < 1e-5 and pkg["Lam"] < 1e-5:
            print(f"  [Stage C] M={M_tgt:.2f} feasible -> stopping M descent.", flush=True)
            break

    # If still >= 33.95, run 1 outer cutting-plane round adding top 20k violated SA_4_IE cuts
    if global_best["cert_ub"] >= 33.95:
        print("\n=== STAGE C+: Outer Cutting-Plane Round with Top Violated SA_4_IE ===", flush=True)
        mat_ie4, meta_ie4, min_ie4, nviol_ie4 = screen_violated_sa4_ie(geom, data, y_warm_C, max_keep=20000, tol=-1e-6)
        out["stages"]["stage_C_sa4ie_screen"] = {"min_val": min_ie4, "n_viol_unique": nviol_ie4, "n_kept": len(meta_ie4)}
        if len(meta_ie4) > 0:
            specs_Cp = specs_C + [("SA_4_IE", mat_ie4, SCALE_MAP["SA_4_IE"], 1.0 / float(len(meta_ie4)), meta_ie4)]
            M_cp = min(34.2, max(33.5, (best_C["raw_ub"] if best_C else 34.0) + 0.25))
            pkg_cp, y_warm_C = solve_lbfgs_cert(
                stab_pkg, specs_Cp, M_target=M_cp, y_init=y_warm_C,
                beta_sched=((150.0, 1000), (500.0, 1600), (1500.0, 2000), (3000.0, 2000)),
                tag="StageCp_SA4IE", y_S33=y_S33,
            )
            out["stages"]["stage_C_sa4ie"] = strip_pkg(pkg_cp)
            maybe_update_best(pkg_cp, specs_Cp)
            save_json()

    # Optional polish if raw_ub < 34.0 but cert_ub in [34.0, 34.15]
    if global_best["raw_ub"] < 34.0 and global_best["cert_ub"] >= 34.0:
        print("\n=== OPTIONAL POLISH: Pushing CERT_UB < 34.0 ===", flush=True)
        M_pol = global_best["raw_ub"] + 0.35
        pkg_pol, _ = solve_lbfgs_cert(
            stab_pkg, global_best_cuts, M_target=M_pol, y_init=global_best["y_cur"],
            beta_sched=((300.0, 1500), (1000.0, 2500), (3000.0, 3500), (6000.0, 4000)),
            maxcor=50, tag="Polish", y_S33=y_S33,
        )
        out["stages"]["polish"] = strip_pkg(pkg_pol)
        maybe_update_best(pkg_pol, global_best_cuts)
        save_json()

    out["global_best"] = strip_pkg(global_best)
    save_json()
    print(
        f"\n================================================================================\n"
        f"*** PHASE 4B COMPLETE ({time.time()-t_all:.1f}s) ***\n"
        f"*** BEST raw_ub = {global_best['raw_ub']:.6f}, ZERO-TOL CERT_UB = {global_best['cert_ub']:.6f} ***\n"
        f"*** PROVES alpha(C_7^3) = 33 (< 34.0): {global_best['proves_alpha_eq_33']} ***\n"
        f"================================================================================",
        flush=True,
    )


if __name__ == "__main__":
    main()
