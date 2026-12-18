#!/usr/bin/env python3
r"""
Phase 4B-2: Non-Stiff CPU-Only Stab_{B_3} Midpoint-Fourier Las_2(C_7^3) + CLQ_3/CLQ_4 + OH7_2..4.

Self-contained solver (zero imports from research/02_discovery_stages/stage23/, zero GPU usage).
Fixes the Phase 4B-1 stiffness bottleneck (s_CLQ4=2500 -> 25, s_CLQ3=250 -> 10) and adds
all exact induced 7-cycle odd-hole facets OH7_2, OH7_3, OH7_4 across all 637 induced C_7
cycles in C_7^3 (using only alpha(C_7) = 3, generalizing directly to C_7^4 and all C_7^d).
"""
import itertools
import json
import math
import os
import time
from collections import defaultdict

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
from ortools.sat.python import cp_model
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p4"
OUT_JSON = os.path.join(OUT_DIR, "p4b2_las2_clq_oh7_c73_out.json")
CERT_NPZ = os.path.join(OUT_DIR, "p4b2_las2_clq_oh7_c73_dual_cert.npz")

N = 343
C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def build_c73_geometry():
    """Build Z_7^3 vertices, adjacency bitmasks, 343 2^3-cliques, 637 induced 7-cycles, and B_3."""
    verts = list(itertools.product(range(7), repeat=3))
    v_arr = np.array(verts, dtype=np.int32)
    c_to_idx = {v: i for i, v in enumerate(verts)}
    neg_c_idx = [c_to_idx[((-v[0]) % 7, (-v[1]) % 7, (-v[2]) % 7)] for v in verts]

    adj_bits = [0] * N
    closed_bits = [0] * N
    non_adj_mask = np.ones((N, N), dtype=bool)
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
    clq_bits = []
    b_shifts = list(itertools.product((0, 1), repeat=3))
    for x in verts:
        bits = 0
        for b in b_shifts:
            u = c_to_idx[((x[0] + b[0]) % 7, (x[1] + b[1]) % 7, (x[2] + b[2]) % 7)]
            bits |= (1 << u)
        clq_bits.append(bits)

    # 637 induced 7-cycles F_{x, s} = {x + t*s mod 7 : t=0..6}, s in {-1,0,1}^3 \ {0} mod +-1
    dirs = []
    for s in itertools.product((-1, 0, 1), repeat=3):
        if s == (0, 0, 0):
            continue
        # Canonicalize: first nonzero entry is +1
        for val in s:
            if val != 0:
                if val == 1:
                    dirs.append(s)
                break
    assert len(dirs) == 13

    seen_cyc = set()
    cyc_bits = []
    cyc_verts = []
    cyc_witness = []  # (x_idx, s0%7, s1%7, s2%7)
    for s in dirs:
        s_mod7 = (s[0] % 7, s[1] % 7, s[2] % 7)
        for xi, x in enumerate(verts):
            vs = [c_to_idx[((x[0] + t * s[0]) % 7, (x[1] + t * s[1]) % 7, (x[2] + t * s[2]) % 7)] for t in range(7)]
            key = frozenset(vs)
            if key in seen_cyc:
                continue
            seen_cyc.add(key)
            # Verify exact induced C_7
            assert len(key) == 7
            for t1 in range(7):
                for t2 in range(t1 + 1, 7):
                    is_e = ((adj_bits[vs[t1]] >> vs[t2]) & 1) == 1
                    want_e = ((t2 - t1) % 7) in (1, 6)
                    assert is_e == want_e
            bits = 0
            for u in vs:
                bits |= (1 << u)
            cyc_bits.append(bits)
            cyc_verts.append(tuple(vs))
            cyc_witness.append((xi, s_mod7[0], s_mod7[1], s_mod7[2]))
    assert len(cyc_bits) == 637, f"Expected 637 cycles, got {len(cyc_bits)}"

    B3 = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
    return {
        "verts": verts, "v_arr": v_arr, "c_to_idx": c_to_idx, "neg_c_idx": neg_c_idx,
        "adj_bits": adj_bits, "closed_bits": closed_bits, "non_adj_mask": non_adj_mask,
        "clq_bits": clq_bits, "cyc_bits": cyc_bits, "cyc_verts": cyc_verts, "cyc_witness": cyc_witness,
        "B3": B3,
    }


def canon_iset_fast(U_tup):
    sz = len(U_tup)
    if sz == 1:
        return (1,)
    if sz == 2:
        u0, u1 = U_tup
        return (2, tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(3))))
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
    t_vid = time.time()
    verts = geom["verts"]
    v_arr = geom["v_arr"]
    c_to_idx = geom["c_to_idx"]
    neg_c_idx = geom["neg_c_idx"]
    non_adj_mask = geom["non_adj_mask"]
    B3 = geom["B3"]

    def is_adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))

    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        two_h = ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)
        if not is_adj((0, 0, 0), two_h):
            seen_h.add(h)
            seen_h.add(((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7))
            h_list.append(h)
    n_st = 1 + len(h_list)
    assert n_st == 159

    Sa_list = [((0, 0, 0),)] + [(((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7), h) for h in h_list]
    Sa_vidx = [[c_to_idx[v] for v in s] for s in Sa_list]
    canon_c_indices = [ci for ci in range(N) if ci <= neg_c_idx[ci]]
    canon_c_arr = np.array(canon_c_indices, dtype=np.int32)

    add_idx = np.empty((N, N), dtype=np.int32)
    for ci, c in enumerate(verts):
        sh = (v_arr + np.array(c, dtype=np.int32)) % 7
        add_idx[ci] = sh[:, 0] * 49 + sh[:, 1] * 7 + sh[:, 2]

    h_to_st = {(0, 0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7)] = 1 + hi

    bd_vperm, bd_sperm = [], []
    for p, s in B3:
        vp = np.array([c_to_idx[((s[0]*v[p[0]])%7, (s[1]*v[p[1]])%7, (s[2]*v[p[2]])%7)] for v in verts], dtype=np.int32)
        sp_arr = np.empty(n_st, dtype=np.int32)
        sp_arr[0] = 0
        for hi, h in enumerate(h_list):
            sp_arr[1 + hi] = h_to_st[((s[0]*h[p[0]])%7, (s[1]*h[p[1]])%7, (s[2]*h[p[2]])%7)]
        bd_vperm.append(vp)
        bd_sperm.append(sp_arr)

    st_seen = [False] * n_st
    st_reps = []
    for a in range(n_st):
        if not st_seen[a]:
            st_reps.append(a)
            for sp_arr in bd_sperm:
                st_seen[sp_arr[a]] = True

    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    var_map = {(1,): 0}
    var_sz = [1]
    var_rep = [((0, 0, 0),)]

    h_vid2 = np.empty(len(h_list), dtype=np.int32)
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
            Sb_t = Sa_list[b]
            for ci in canon_c_arr[ok_c].tolist():
                c = verts[ci]
                U = set(Sa_t)
                for vb in Sb_t:
                    U.add(((c[0] + vb[0]) % 7, (c[1] + vb[1]) % 7, (c[2] + vb[2]) % 7))
                Us = tuple(sorted(U))
                ck = canon_iset_fast(Us)
                vid = var_map.get(ck)
                if vid is None:
                    vid = len(var_map)
                    var_map[ck] = vid
                    var_sz.append(ck[0])
                    var_rep.append(Us)
                VID[a, b, ci] = vid
                VID[a, b, neg_c_idx[ci]] = vid

    filled_a = set(st_reps)
    for gi in range(len(B3)):
        sp_arr, vp = bd_sperm[gi], bd_vperm[gi]
        for a0 in st_reps:
            a1 = int(sp_arr[a0])
            if a1 not in filled_a:
                VID[a1][np.ix_(sp_arr, vp)] = VID[a0]
                filled_a.add(a1)
    assert len(filled_a) == n_st
    n_vars = len(var_map)
    assert n_vars == 22671

    orb_size = np.empty(n_vars, dtype=np.int64)
    for vid, U in enumerate(var_rep):
        U_set = set(U)
        stab = 0
        for p, s in B3:
            gU = [((s[0] * u[p[0]]) % 7, (s[1] * u[p[1]]) % 7, (s[2] * u[p[2]]) % 7) for u in U]
            gu0 = gU[0]
            for target in U:
                sh0, sh1, sh2 = (target[0] - gu0[0]) % 7, (target[1] - gu0[1]) % 7, (target[2] - gu0[2]) % 7
                if all(((v[0] + sh0) % 7, (v[1] + sh1) % 7, (v[2] + sh2) % 7) in U_set for v in gU):
                    stab += 1
        orb_size[vid] = (343 * 48) // stab

    k_orb_to_list = {}
    for ki, k in enumerate(verts):
        ck = tuple(sorted(min(x, (-x) % 7) for x in k))
        k_orb_to_list.setdefault(ck, []).append(ki)
    k_reps = [(verts[v[0]], v[0], len(v), v) for _, v in sorted(k_orb_to_list.items())]
    assert len(k_reps) == 20

    print(f"[VID] Built n_vars={n_vars}, k_orbs=20 in {time.time()-t_vid:.2f}s", flush=True)
    return {
        "n_st": n_st, "n_vars": n_vars, "h_list": h_list, "h_to_st": h_to_st, "h_vid2": h_vid2,
        "VID": VID, "var_map": var_map, "var_sz": np.array(var_sz, dtype=np.int32),
        "var_rep": var_rep, "orb_size": orb_size, "canon_c_indices": canon_c_indices, "k_reps": k_reps,
    }


def build_stab_triv_blocks_d3(geom, data):
    t_blk = time.time()
    verts = geom["verts"]
    neg_c = geom["neg_c_idx"]
    B3 = geom["B3"]
    n_st, n_vars = data["n_st"], data["n_vars"]
    h_list, h_to_st, h_vid2 = data["h_list"], data["h_to_st"], data["h_vid2"]
    VID, canon_c, k_reps = data["VID"], data["canon_c_indices"], data["k_reps"]
    sqN, s2 = math.sqrt(float(N)), math.sqrt(2.0)

    VID_pad_canon = np.where(VID[:, :, canon_c] >= 0, VID[:, :, canon_c], n_vars).astype(np.int32)
    blocks_meta, A_cols_list = [], []
    triv_z00_idx, cur_off = None, 0

    for (k, _, _, _) in k_reps:
        neg_k = ((-k[0]) % 7, (-k[1]) % 7, (-k[2]) % 7)
        stab = [(pr, sg) for pr, sg in B3
                if ((sg[0]*k[pr[0]])%7, (sg[1]*k[pr[1]])%7, (sg[2]*k[pr[2]])%7) in (k, neg_k)]
        st_orbs, seen_s = [], set()
        for a in range(n_st):
            if a in seen_s:
                continue
            h0 = (0, 0, 0) if a == 0 else h_list[a - 1]
            orb = sorted({h_to_st[((sg[0]*h0[pr[0]])%7, (sg[1]*h0[pr[1]])%7, (sg[2]*h0[pr[2]])%7)] for pr, sg in stab})
            for u in orb:
                seen_s.add(u)
            st_orbs.append(orb)
        r_k = len(st_orbs)
        is_zero_k = (k == (0, 0, 0))
        dm = r_k + 1 if is_zero_k else r_k
        if is_zero_k:
            triv_z00_idx = cur_off

        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0]+k[1]*verts[ci][1]+k[2]*verts[ci][2])%7)/7.0)
            for ci in canon_c
        ], dtype=np.float64)

        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col); scale.append(1.0 if row == col else s2)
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
                orb1, orb2 = st_orbs[rw - shift], st_orbs[cl - shift]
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
    print(f"[StabBlocks] Built 20 blocks (nx_z={cur_off}) in {time.time()-t_blk:.2f}s", flush=True)
    return {
        "nx_z": cur_off, "triv_z00_idx": triv_z00_idx, "blocks_meta": blocks_meta,
        "A_Z_csr": A_Z_csr, "A_1pt_csr": A_1pt_csr,
    }


def rows_to_csc_and_meta(n_vars, unique_rows_dict):
    indptr = [0]
    indices, data_v, meta_list = [], [], []
    for key, meta in unique_rows_dict.items():
        for vid, val in key:
            indices.append(vid)
            data_v.append(float(val))
        indptr.append(len(indices))
        meta_list.append(meta)
    n_cuts = len(meta_list)
    if n_cuts == 0:
        return sp.csc_matrix((n_vars, 0), dtype=np.float64), []
    mat = sp.csc_matrix(
        (np.array(data_v, dtype=np.float64), np.array(indices, dtype=np.int32), np.array(indptr, dtype=np.int32)),
        shape=(n_vars, n_cuts),
    )
    return mat, meta_list


def build_clq_and_oh7_families(geom, data):
    """Build active clique families (CLQ_3, CLQ_4) and induced 7-cycle odd-hole families (OH7_2, OH7_3, OH7_4)."""
    t_cut = time.time()
    verts = geom["verts"]
    c_to_idx = geom["c_to_idx"]
    closed_bits = geom["closed_bits"]
    clq_bits = geom["clq_bits"]
    cyc_bits = geom["cyc_bits"]
    cyc_verts = geom["cyc_verts"]
    cyc_witness = geom["cyc_witness"]
    ALL_MASK = (1 << N) - 1

    var_map, var_sz, var_rep, n_vars = data["var_map"], data["var_sz"], data["var_rep"], data["n_vars"]

    def bits_to_list(bits):
        out = []
        while bits:
            lsb = bits & -bits
            out.append(lsb.bit_length() - 1)
            bits ^= lsb
        return out

    def key_of(rd):
        return tuple(sorted((k, v) for k, v in rd.items() if v != 0))

    vids_sz2 = [v for v in range(n_vars) if var_sz[v] == 2]
    vids_sz3 = [v for v in range(n_vars) if var_sz[v] == 3]

    fams = {}

    # 1. CLQ_3
    d_clq3 = {}
    for vid2 in vids_sz2:
        T2 = var_rep[vid2]
        t_idx = tuple(c_to_idx[u] for u in T2)
        ok2 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]])
        w_to_v3 = {}
        for xi in range(N):
            wb = clq_bits[xi] & ok2
            if wb.bit_count() >= 2:
                rd = defaultdict(int)
                rd[vid2] += 1
                for wi in bits_to_list(wb):
                    v3 = w_to_v3.get(wi)
                    if v3 is None:
                        v3 = var_map[canon_iset_fast(tuple(sorted(T2 + (verts[wi],))))]
                        w_to_v3[wi] = v3
                    rd[v3] -= 1
                k = key_of(rd)
                if k not in d_clq3:
                    d_clq3[k] = ("CLQ_3", t_idx, (xi,))
    fams["CLQ_3"] = rows_to_csc_and_meta(n_vars, d_clq3)

    # 2. CLQ_4
    d_clq4 = {}
    for vid3 in vids_sz3:
        T3 = var_rep[vid3]
        t_idx = tuple(c_to_idx[u] for u in T3)
        ok3 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]] | closed_bits[t_idx[2]])
        w_to_v4 = {}
        for xi in range(N):
            wb = clq_bits[xi] & ok3
            if wb.bit_count() >= 2:
                rd = defaultdict(int)
                rd[vid3] += 1
                for wi in bits_to_list(wb):
                    v4 = w_to_v4.get(wi)
                    if v4 is None:
                        v4 = var_map[canon_iset_fast(tuple(sorted(T3 + (verts[wi],))))]
                        w_to_v4[wi] = v4
                    rd[v4] -= 1
                k = key_of(rd)
                if k not in d_clq4:
                    d_clq4[k] = ("CLQ_4", t_idx, (xi,))
    fams["CLQ_4"] = rows_to_csc_and_meta(n_vars, d_clq4)

    # 3. OH7_2 (|T|=1, T={0}, full 7-cycle disjoint from N[0])
    d_oh2 = {}
    ok1 = ALL_MASK ^ closed_bits[0]
    w_to_v2 = {}
    for ci in range(len(cyc_bits)):
        cb = cyc_bits[ci]
        if (cb & ok1) == cb:
            rd = defaultdict(int)
            rd[0] += 3
            for wi in cyc_verts[ci]:
                v2 = w_to_v2.get(wi)
                if v2 is None:
                    v2 = var_map[canon_iset_fast(tuple(sorted(((0, 0, 0), verts[wi]))))]
                    w_to_v2[wi] = v2
                rd[v2] -= 1
            k = key_of(rd)
            if k not in d_oh2:
                d_oh2[k] = ("OH7_2", (0,), cyc_witness[ci])
    fams["OH7_2"] = rows_to_csc_and_meta(n_vars, d_oh2)

    # 4. OH7_3 (|T|=2, full 7-cycle disjoint from N[T2])
    d_oh3 = {}
    for vid2 in vids_sz2:
        T2 = var_rep[vid2]
        t_idx = tuple(c_to_idx[u] for u in T2)
        ok2 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]])
        w_to_v3 = {}
        for ci in range(len(cyc_bits)):
            cb = cyc_bits[ci]
            if (cb & ok2) == cb:
                rd = defaultdict(int)
                rd[vid2] += 3
                for wi in cyc_verts[ci]:
                    v3 = w_to_v3.get(wi)
                    if v3 is None:
                        v3 = var_map[canon_iset_fast(tuple(sorted(T2 + (verts[wi],))))]
                        w_to_v3[wi] = v3
                    rd[v3] -= 1
                k = key_of(rd)
                if k not in d_oh3:
                    d_oh3[k] = ("OH7_3", t_idx, cyc_witness[ci])
    fams["OH7_3"] = rows_to_csc_and_meta(n_vars, d_oh3)

    # 5. OH7_4 (|T|=3, full 7-cycle disjoint from N[T3])
    d_oh4 = {}
    for vid3 in vids_sz3:
        T3 = var_rep[vid3]
        t_idx = tuple(c_to_idx[u] for u in T3)
        ok3 = ALL_MASK ^ (closed_bits[t_idx[0]] | closed_bits[t_idx[1]] | closed_bits[t_idx[2]])
        w_to_v4 = {}
        for ci in range(len(cyc_bits)):
            cb = cyc_bits[ci]
            if (cb & ok3) == cb:
                rd = defaultdict(int)
                rd[vid3] += 3
                for wi in cyc_verts[ci]:
                    v4 = w_to_v4.get(wi)
                    if v4 is None:
                        v4 = var_map[canon_iset_fast(tuple(sorted(T3 + (verts[wi],))))]
                        w_to_v4[wi] = v4
                    rd[v4] -= 1
                k = key_of(rd)
                if k not in d_oh4:
                    d_oh4[k] = ("OH7_4", t_idx, cyc_witness[ci])
    fams["OH7_4"] = rows_to_csc_and_meta(n_vars, d_oh4)

    summary = {k: (int(m.shape[1]), int(m.nnz)) for k, (m, _) in fams.items()}
    print(f"[Cuts] Built CLQ_3/4 + OH7_2..4 in {time.time()-t_cut:.2f}s: {summary}", flush=True)
    return fams


def build_witness_33_and_random_is(geom):
    verts = geom["verts"]
    adj_bits = geom["adj_bits"]
    M_L = ((1, 3, 6), (6, 1, 3), (3, 6, 1))
    wl_idx = [
        i for i, p in enumerate(verts)
        if all((M_L[r][0]*p[0] + M_L[r][1]*p[1] + M_L[r][2]*p[2]) % 7 in (0, 1, 2, 5, 6) for r in range(3))
    ]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{k}") for k in range(len(wl_idx))]
    for a in range(len(wl_idx)):
        for b in range(a + 1, len(wl_idx)):
            if (adj_bits[wl_idx[a]] >> wl_idx[b]) & 1:
                m.Add(x[a] + x[b] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    assert s.Solve(m) == cp_model.OPTIMAL
    S33 = [wl_idx[k] for k in range(len(wl_idx)) if s.Value(x[k]) == 1]
    assert len(S33) == 33

    rng = np.random.default_rng(20261208)
    rand_sets = []
    for _ in range(15):
        sel, used = [], 0
        for u in rng.permutation(N).tolist():
            if not ((used >> u) & 1):
                sel.append(u)
                used |= (1 << u) | adj_bits[u]
        rand_sets.append(sel)
    return S33, rand_sets


def moment_vector_of_iset(geom, data, S_idx):
    verts, var_map, orb_size, n_vars = geom["verts"], data["var_map"], data["orb_size"], data["n_vars"]
    S_v = sorted(verts[i] for i in S_idx)
    m = len(S_v)
    cnt = np.zeros(n_vars, dtype=np.int64)
    cnt[0] = m
    for i in range(m):
        u0 = S_v[i]
        for j in range(i + 1, m):
            u1 = S_v[j]
            cnt[var_map[canon_iset_fast((u0, u1))]] += 1
            for k in range(j + 1, m):
                u2 = S_v[k]
                cnt[var_map[canon_iset_fast((u0, u1, u2))]] += 1
                for l in range(k + 1, m):
                    cnt[var_map[canon_iset_fast((u0, u1, u2, S_v[l]))]] += 1
    return cnt.astype(np.float64) / orb_size.astype(np.float64)


def run_soundness_gate(geom, data, stab_pkg, fams):
    t_s = time.time()
    S33, rand_sets = build_witness_33_and_random_is(geom)
    all_sets = [("S33", S33)] + [(f"rand_{i}", s) for i, s in enumerate(rand_sets)]
    fam_T = {name: mat.T.tocsr() for name, (mat, _) in fams.items()}
    min_cut = {name: 1e9 for name in fams}
    y_S33 = None
    for label, S in all_sets:
        yS = moment_vector_of_iset(geom, data, S)
        if label == "S33":
            y_S33 = yS
        for name, FT in fam_T.items():
            mc = float(np.min(FT @ yS))
            if mc < min_cut[name]:
                min_cut[name] = mc
            assert mc >= -1e-13, f"Soundness fail on {label} {name}: {mc}"
    print(
        f"[SOUNDNESS GATE PASS ({time.time()-t_s:.2f}s)] 16 sets (incl. S33): "
        f"{ {k: f'{v:+.2e}' for k, v in min_cut.items()} }",
        flush=True,
    )
    return S33, y_S33


def solve_lbfgs_cert(stab_pkg, cut_specs, M_target, y_init=None,
                     beta_sched=((100.0, 900), (300.0, 1400), (700.0, 1800), (1400.0, 2000)),
                     maxcor=40, tag="run", y_S33=None):
    t_run = time.time()
    n_vars = stab_pkg["A_Z_csr"].shape[0]
    nx_z = stab_pkg["nx_z"]
    triv_z00_idx = stab_pkg["triv_z00_idx"]
    blocks_meta = stab_pkg["blocks_meta"]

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
        sh_neg = -s_vec * h_lin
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

    last_pkg = None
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

        s33_ip = float(Z0_00 + np.dot(g_cert, y_S33)) if y_S33 is not None else 0.0
        assert s33_ip >= -1e-10, f"CRITICAL SOUNDNESS BUG: S33_ip = {s33_ip}"

        mass_by_fam = {fname: round(float(np.sum(lam_cert[c0:c1] / s_vec[c0:c1])), 5) for fname, c0, c1 in fam_slices}

        print(
            f"  [{tag} M={M_target:.2f} b={beta:5.0f}] nit={res.nit:4d} ({time.time()-tb:5.1f}s) | "
            f"Lam={lam_val:+.3e} FW={fw_gap:.2e} | raw={raw_ub:8.5f} | CERT={cert_ub:9.5f} | "
            f"S33={s33_ip:+.2e} | mass={mass_by_fam}",
            flush=True,
        )

        cur_pkg = {
            "tag": tag, "M_target": M_target, "beta": beta, "w_max": w_max,
            "Lam": lam_val, "FW": fw_gap, "Z0_00": Z0_00, "g0": g0, "sum_g_pos": sum_g_pos,
            "raw_ub": raw_ub, "cert_ub": cert_ub, "proves_alpha_eq_33": bool(cert_ub < 34.0),
            "s33_ip": s33_ip, "mass_by_fam": mass_by_fam, "Z_list": Z_list, "lam_cert": lam_cert,
            "y_cur": y_cur.copy(), "elapsed_s": round(time.time() - t_run, 2),
        }
        last_pkg = cur_pkg
        if cert_ub < best_cert:
            best_cert = cert_ub
            best_pkg = cur_pkg

        if beta >= 700.0 and w_max < 1e-5 and lam_val < -1e-5:
            print(f"    -> M={M_target:.2f} feasible (w_max={w_max:.2e}, Lam={lam_val:.2e}), stopping beta climb.", flush=True)
            break

    return best_pkg, last_pkg, y_cur


def save_certificate_npz(path, stab_pkg, best_pkg, cut_specs, lam_thresh=1e-12):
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

    act_indptr = [0]
    act_indices, act_data, act_lam, act_type, act_T, act_extra = [], [], [], [], [], []
    cur_off = n_1pt
    for name, mat_csc, _, _, meta_list in cut_specs:
        nc = mat_csc.shape[1]
        if nc == 0:
            continue
        sub_lam = lam_all[cur_off:cur_off + nc]
        for ci in np.nonzero(sub_lam > lam_thresh)[0].tolist():
            c0, c1 = int(mat_csc.indptr[ci]), int(mat_csc.indptr[ci + 1])
            act_indices.extend(mat_csc.indices[c0:c1].tolist())
            act_data.extend(mat_csc.data[c0:c1].tolist())
            act_indptr.append(len(act_indices))
            act_lam.append(float(sub_lam[ci]))
            ctype, T_idx, ex_idx = meta_list[ci]
            act_type.append(ctype)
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
    print(f"[Saved Cert] {path}: CERT_UB={best_pkg['cert_ub']:.6f}, active_cuts={len(act_lam)}", flush=True)


def strip_pkg(pkg):
    if pkg is None:
        return None
    return {k: v for k, v in pkg.items() if k not in ("Z_list", "lam_cert", "y_cur")}


def main():
    t_all = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    print("=== PHASE 4B-2: Non-Stiff Las_2(C_7^3) + CLQ_3/4 + Induced 7-Cycle OH7_2..4 ===", flush=True)

    geom = build_c73_geometry()
    data = build_midpoint_las2_vid_d3(geom)
    stab_pkg = build_stab_triv_blocks_d3(geom, data)
    fams = build_clq_and_oh7_families(geom, data)
    S33, y_S33 = run_soundness_gate(geom, data, stab_pkg, fams)

    out = {
        "n_vars": data["n_vars"],
        "nx_z": stab_pkg["nx_z"],
        "cut_counts": {k: {"n_cuts": int(m.shape[1]), "nnz": int(m.nnz)} for k, (m, _) in fams.items()},
        "stage1_clq34": {},
        "stage2_clq34_oh7": {},
    }

    def save_json():
        out["elapsed_total_s"] = round(time.time() - t_all, 2)
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    global_best = None
    global_best_cuts = None

    def maybe_update(pkg, specs):
        nonlocal global_best, global_best_cuts
        if pkg is not None and (global_best is None or pkg["cert_ub"] < global_best["cert_ub"]):
            global_best = pkg
            global_best_cuts = specs
            save_certificate_npz(CERT_NPZ, stab_pkg, global_best, global_best_cuts)

    def make_specs(scale_dict):
        specs = []
        for nm, s_val in scale_dict.items():
            mat, meta = fams[nm]
            if mat.shape[1] > 0:
                specs.append((nm, mat, s_val, 1.0 / float(mat.shape[1]), meta))
        return specs

    # =========================================================================
    # STAGE 1: Non-Stiff Las_2 + CLQ_3 + CLQ_4
    # =========================================================================
    print("\n=== STAGE 1: Non-Stiff Las_2 + CLQ_3 (s=10) + CLQ_4 (s=25) ===", flush=True)
    specs_S1 = make_specs({"CLQ_3": 10.0, "CLQ_4": 25.0})
    y_w = None
    best_S1 = None
    for M_tgt in [34.8, 34.4, 34.1, 33.8]:
        bp, lp, y_w = solve_lbfgs_cert(
            stab_pkg, specs_S1, M_target=M_tgt, y_init=y_w,
            beta_sched=((100.0, 900), (300.0, 1400), (700.0, 1800), (1400.0, 2000)),
            maxcor=40, tag="S1_CLQ34", y_S33=y_S33,
        )
        out["stage1_clq34"][f"M{M_tgt:.2f}"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        if bp is not None and (best_S1 is None or bp["cert_ub"] < best_S1["cert_ub"]):
            best_S1 = bp
        maybe_update(bp, specs_S1)
        save_json()
        if lp["Lam"] < -1e-5 and lp["w_max"] < 1e-5:
            print(f"  [Stage 1] M={M_tgt:.2f} feasible -> stopping M descent.", flush=True)
            break

    # Diagnostic scan of OH7_2, OH7_3, OH7_4 on Stage 1 primal y_w
    oh7_diag = {}
    print("\n--- Diagnostic OH7_2..4 Violation Scan on Stage 1 Primal y ---", flush=True)
    for nm in ("OH7_2", "OH7_3", "OH7_4"):
        mat, _ = fams[nm]
        vals = mat.T @ y_w
        nv = int(np.sum(vals < -1e-6))
        mv = float(np.min(vals))
        oh7_diag[nm] = {"min_val": mv, "n_viol_1e-6": nv, "n_total": int(mat.shape[1])}
        print(f"  {nm:8s}: min={mv:+.4e}, viol(< -1e-6)={nv:6d} / {mat.shape[1]}", flush=True)
    out["oh7_diag_on_s1_y"] = oh7_diag
    save_json()

    # =========================================================================
    # STAGE 2: Non-Stiff Las_2 + CLQ_3 + CLQ_4 + OH7_2 + OH7_3 + OH7_4
    # =========================================================================
    print("\n=== STAGE 2: Non-Stiff Las_2 + CLQ_3/4 + OH7_2..4 ===", flush=True)
    specs_S2 = make_specs({"CLQ_3": 10.0, "CLQ_4": 25.0, "OH7_2": 5.0, "OH7_3": 15.0, "OH7_4": 35.0})
    y_w2 = y_w
    best_S2 = None
    M_list_S2 = [34.6, 34.2, 33.8, 33.4]
    for M_tgt in M_list_S2:
        bp, lp, y_w2 = solve_lbfgs_cert(
            stab_pkg, specs_S2, M_target=M_tgt, y_init=y_w2,
            beta_sched=((100.0, 900), (300.0, 1400), (700.0, 1800), (1400.0, 2000)),
            maxcor=40, tag="S2_CLQ_OH7", y_S33=y_S33,
        )
        out["stage2_clq34_oh7"][f"M{M_tgt:.2f}"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        if bp is not None and (best_S2 is None or bp["cert_ub"] < best_S2["cert_ub"]):
            best_S2 = bp
        maybe_update(bp, specs_S2)
        save_json()
        if lp["Lam"] < -1e-5 and lp["w_max"] < 1e-5:
            print(f"  [Stage 2] M={M_tgt:.2f} feasible -> stopping M descent.", flush=True)
            break

    # If M=33.4 still had Lam > 0, push M=33.2
    if best_S2 is not None and out["stage2_clq34_oh7"].get("M33.40", {}).get("last_beta", {}).get("Lam", -1.0) > 0:
        bp, lp, y_w2 = solve_lbfgs_cert(
            stab_pkg, specs_S2, M_target=33.2, y_init=y_w2,
            beta_sched=((100.0, 900), (300.0, 1400), (700.0, 1800), (1400.0, 2000)),
            maxcor=40, tag="S2_CLQ_OH7", y_S33=y_S33,
        )
        out["stage2_clq34_oh7"]["M33.20"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        maybe_update(bp, specs_S2)
        save_json()

    # Optional focused polish if raw_ub < 34.0 but cert_ub >= 34.0
    if global_best is not None and global_best["raw_ub"] < 34.0 and global_best["cert_ub"] >= 34.0:
        print("\n=== FOCUSED POLISH: Driving CERT_UB < 34.0 ===", flush=True)
        M_pol = global_best["raw_ub"] + 0.45
        pol_specs = [(nm, mat, s * (0.5 if global_best["FW"] > 1e-3 else 1.0), w, meta)
                     for (nm, mat, s, w, meta) in global_best_cuts]
        bp, lp, _ = solve_lbfgs_cert(
            stab_pkg, pol_specs, M_target=M_pol, y_init=global_best["y_cur"],
            beta_sched=((300.0, 1500), (800.0, 2200), (1600.0, 2800), (3000.0, 3000)),
            maxcor=50, tag="Polish", y_S33=y_S33,
        )
        out["polish"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        maybe_update(bp, pol_specs)
        save_json()

    out["global_best"] = strip_pkg(global_best)
    save_json()
    print(
        f"\n================================================================================\n"
        f"*** PHASE 4B-2 COMPLETE ({time.time()-t_all:.1f}s) ***\n"
        f"*** BEST raw_ub = {global_best['raw_ub']:.6f}, ZERO-TOL CERT_UB = {global_best['cert_ub']:.6f} ***\n"
        f"*** PROVES alpha(C_7^3) = 33 (< 34.0): {global_best['proves_alpha_eq_33']} ***\n"
        f"================================================================================",
        flush=True,
    )


if __name__ == "__main__":
    main()
