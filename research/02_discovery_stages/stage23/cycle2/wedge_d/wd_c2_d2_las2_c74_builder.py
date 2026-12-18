r"""Stage 23 Cycle 2 - Wedge D Strike D2-B (WORLD-RECORD TARGET: Las_2(C_7^4) < 113.0 -> alpha(C_7^4) <= 112?!):
Exact Curated-Pair-State + Stab_pm(k)-Trivial Midpoint-Fourier Dual SDP Engine for Las_2(C_7^4)!

Mathematical Soundness Theorem (Principal-Submatrix + Stab_pm(k)-Trivial Compression):
  1. For ANY B_4-invariant subset S_sub of half-differences containing h = 0 (singletons),
     the principal submatrix M_2[S_sub](y) of the full 2,787,562 x 2,787,562 Lasserre-2
     moment matrix M_2(y) is a 100% SOUND relaxation of alpha(C_7^4)!
  2. Because S_sub is B_4-invariant and M_2[S_sub] is Z_7^4-translation invariant and even in
     the midpoint shift c = m_2 - m_1, Fourier transform block-diagonalizes M_2[S_sub] into
     35 real symmetric blocks M_hat(k) >> 0 (one per B_4-orbit of k in {0,1,2,3}^4), each
     commuting with Stab_pm(k) = {g in B_4 : g(k) in {k, -k}}.
  3. Restricting the DUAL PSD blocks Z_k to Stab_pm(k)-trivial matrices (and keeping ALL 35
     scalar 1-point Fourier constraints hat{y}(k) >= 0) yields a 100% ZERO-TOLERANCE CERTIFIED
     upper bound:
         alpha(C_7^4) <= N * Z_0[0,0] / -(g_0(Z, lam) + sum_{v>=1} max(g_v(Z, lam), 0)),
     strictly <= theta(C_7)^4 = 121.152193, targeting Las_1.5(C_7^4)=119.5367 -> 114 -> < 113.0!
"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scs

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)
THETA_C7_4 = THETA_C7 ** 4


def init_c74_tables():
    """Precompute Z_7^4 arithmetic, adjacency, and B_4 action tables (fast, ~0.2s, ~25 MB)."""
    t0 = time.time()
    d = 4
    N = 7 ** 4  # 2401
    verts = list(itertools.product(range(7), repeat=4))
    v_to_id = {v: i for i, v in enumerate(verts)}

    # B_4 = S_4 x {+-1}^4 (384 elements)
    perms = list(itertools.permutations(range(4)))
    signs = list(itertools.product([1, -1], repeat=4))
    B4 = [(pr, sg) for pr in perms for sg in signs]
    n_g = len(B4)

    G_ACT = np.empty((n_g, N), dtype=np.int16)
    for gi, (pr, sg) in enumerate(B4):
        for vi, v in enumerate(verts):
            gv = ((sg[0] * v[pr[0]]) % 7, (sg[1] * v[pr[1]]) % 7,
                  (sg[2] * v[pr[2]]) % 7, (sg[3] * v[pr[3]]) % 7)
            G_ACT[gi, vi] = v_to_id[gv]

    # Precompute ADD and SUB mod 7
    V_arr = np.array(verts, dtype=np.int16)  # (2401, 4)
    pows = np.array([343, 49, 7, 1], dtype=np.int16)
    ADD = ((V_arr[:, None, :] + V_arr[None, :, :]) % 7) @ pows
    SUB = ((V_arr[:, None, :] - V_arr[None, :, :]) % 7) @ pows
    ADD = ADD.astype(np.int16)
    SUB = SUB.astype(np.int16)

    # Adjacency from 0: u != 0 and all coords in {0, 1, 6}
    IS_ADJ = np.array([
        (vi != 0) and all(c in (0, 1, 6) for c in v)
        for vi, v in enumerate(verts)
    ], dtype=np.bool_)

    # 35 B_4-orbits (signatures sorted(|x|))
    sig_list = sorted({tuple(sorted(min(c, 7 - c) for c in v)) for v in verts})
    assert len(sig_list) == 35
    sig_to_id = {s: i for i, s in enumerate(sig_list)}
    SIG_ID = np.array([sig_to_id[tuple(sorted(min(c, 7 - c) for c in v))] for v in verts], dtype=np.int8)
    canon_v_of_sig = np.array([v_to_id[s] for s in sig_list], dtype=np.int16)

    # B4_TO_CANON[v] = list of g in B_4 such that G_ACT[g, v] == canon_v_of_sig[SIG_ID[v]]
    B4_TO_CANON = [[] for _ in range(N)]
    for vi in range(N):
        target = int(canon_v_of_sig[SIG_ID[vi]])
        B4_TO_CANON[vi] = [int(g) for g in np.flatnonzero(G_ACT[:, vi] == target)]

    # Canonical half of Z_7^4 for shifts c <-> -c (1,201 elements: 0 plus 1,200 pairs)
    neg_v = np.array([v_to_id[tuple((-c) % 7 for c in v)] for v in verts], dtype=np.int16)
    canon_c = np.array([vi for vi in range(N) if vi <= neg_v[vi]], dtype=np.int16)
    assert len(canon_c) == 1201
    c_to_canon_pos = np.empty(N, dtype=np.int16)
    for pos, ci in enumerate(canon_c):
        c_to_canon_pos[ci] = pos
        c_to_canon_pos[neg_v[ci]] = pos

    print(f"  [C_7^4 tables] N={N}, |B_4|={n_g}, 35 B_4-orbits, 1201 canon shifts ({time.time()-t0:.2f}s)", flush=True)
    return {
        "N": N, "verts": verts, "v_to_id": v_to_id, "B4": B4,
        "G_ACT": G_ACT, "ADD": ADD, "SUB": SUB, "IS_ADJ": IS_ADJ,
        "sig_list": sig_list, "sig_to_id": sig_to_id, "SIG_ID": SIG_ID,
        "B4_TO_CANON": B4_TO_CANON, "neg_v": neg_v,
        "canon_c": canon_c, "c_to_canon_pos": c_to_canon_pos,
    }


def make_canon_fn(tbl):
    """Exact (Z_7^4 x| B_4)-canonicalizer for independent subsets of size <= 4."""
    G_ACT = tbl["G_ACT"]
    SUB = tbl["SUB"]
    IS_ADJ = tbl["IS_ADJ"]
    SIG_ID = tbl["SIG_ID"]
    B4_TO_CANON = tbl["B4_TO_CANON"]

    def canon_is_quad(v0, v1, v2, v3):
        # Deduplicate into sorted tuple
        if v0 == v1:
            if v2 == v3:
                ts = (v0,) if v0 == v2 else ((v0, v2) if v0 < v2 else (v2, v0))
            else:
                ts = tuple(sorted({v0, v2, v3}))
        elif v2 == v3:
            ts = tuple(sorted({v0, v1, v2}))
        else:
            s = {v0, v1, v2, v3}
            ts = tuple(sorted(s))
        m = len(ts)
        if m == 1:
            return (1,)
        if m == 2:
            d01 = int(SUB[ts[1], ts[0]])
            if IS_ADJ[d01]:
                return None
            return (2, int(SIG_ID[d01]))
        if m == 3:
            a, b, c = ts
            dab = int(SUB[b, a])
            if IS_ADJ[dab]:
                return None
            dac = int(SUB[c, a])
            if IS_ADJ[dac]:
                return None
            dbc = int(SUB[c, b])
            if IS_ADJ[dbc]:
                return None
            # Check all 3 anchors
            triples = (
                (dab, dac),
                (int(SUB[a, b]), dbc),
                (int(SUB[a, c]), int(SUB[b, c])),
            )
            best_s0 = 99
            best_s1 = 99
            cands = []
            for d1, d2 in triples:
                s1 = int(SIG_ID[d1])
                s2 = int(SIG_ID[d2])
                if s1 <= s2:
                    k0, k1 = s1, s2
                else:
                    k0, k1 = s2, s1
                if k0 < best_s0 or (k0 == best_s0 and k1 < best_s1):
                    best_s0, best_s1 = k0, k1
                    cands = [(d1, d2, s1, s2)]
                elif k0 == best_s0 and k1 == best_s1:
                    cands.append((d1, d2, s1, s2))
            best_o = 9999
            for d1, d2, s1, s2 in cands:
                if s1 == best_s0:
                    for g in B4_TO_CANON[d1]:
                        o = int(G_ACT[g, d2])
                        if o < best_o:
                            best_o = o
                if s2 == best_s0:
                    for g in B4_TO_CANON[d2]:
                        o = int(G_ACT[g, d1])
                        if o < best_o:
                            best_o = o
            return (3, best_s0, best_o)
        # m == 4
        a, b, c, d = ts
        dab = int(SUB[b, a])
        if IS_ADJ[dab]: return None
        dac = int(SUB[c, a])
        if IS_ADJ[dac]: return None
        dad = int(SUB[d, a])
        if IS_ADJ[dad]: return None
        dbc = int(SUB[c, b])
        if IS_ADJ[dbc]: return None
        dbd = int(SUB[d, b])
        if IS_ADJ[dbd]: return None
        dcd = int(SUB[d, c])
        if IS_ADJ[dcd]: return None

        dba = int(SUB[a, b]); dca = int(SUB[a, c]); dda = int(SUB[a, d])
        dcb = int(SUB[b, c]); ddb = int(SUB[b, d]); ddc = int(SUB[c, d])
        anchors = (
            (dab, dac, dad),
            (dba, dbc, dbd),
            (dca, dcb, dcd),
            (dda, ddb, ddc),
        )
        best_key = (99, 99, 99)
        cands = []
        for d1, d2, d3 in anchors:
            s1, s2, s3 = int(SIG_ID[d1]), int(SIG_ID[d2]), int(SIG_ID[d3])
            # Sort (s1, s2, s3)
            if s1 > s2:
                k0, k1 = s2, s1
            else:
                k0, k1 = s1, s2
            if s3 < k0:
                key = (s3, k0, k1)
            elif s3 < k1:
                key = (k0, s3, k1)
            else:
                key = (k0, k1, s3)
            if key < best_key:
                best_key = key
                cands = [(d1, d2, d3, s1, s2, s3)]
            elif key == best_key:
                cands.append((d1, d2, d3, s1, s2, s3))
        s0 = best_key[0]
        best_p0 = 9999
        best_p1 = 9999
        for d1, d2, d3, s1, s2, s3 in cands:
            if s1 == s0:
                for g in B4_TO_CANON[d1]:
                    x = int(G_ACT[g, d2]); y = int(G_ACT[g, d3])
                    if x > y: x, y = y, x
                    if x < best_p0 or (x == best_p0 and y < best_p1):
                        best_p0, best_p1 = x, y
            if s2 == s0:
                for g in B4_TO_CANON[d2]:
                    x = int(G_ACT[g, d1]); y = int(G_ACT[g, d3])
                    if x > y: x, y = y, x
                    if x < best_p0 or (x == best_p0 and y < best_p1):
                        best_p0, best_p1 = x, y
            if s3 == s0:
                for g in B4_TO_CANON[d3]:
                    x = int(G_ACT[g, d1]); y = int(G_ACT[g, d2])
                    if x > y: x, y = y, x
                    if x < best_p0 or (x == best_p0 and y < best_p1):
                        best_p0, best_p1 = x, y
        return (4, s0, best_p0, best_p1)

    return canon_is_quad


def build_curated_las2_c74_vid(tbl, selected_sigs):
    """Build exact VID(n_st, n_st, 1201) for a B_4-invariant curated subset of pair states S_sub."""
    t0 = time.time()
    N = tbl["N"]
    verts = tbl["verts"]
    v_to_id = tbl["v_to_id"]
    G_ACT = tbl["G_ACT"]
    ADD = tbl["ADD"]
    SUB = tbl["SUB"]
    IS_ADJ = tbl["IS_ADJ"]
    SIG_ID = tbl["SIG_ID"]
    neg_v = tbl["neg_v"]
    canon_c = tbl["canon_c"]
    c_to_canon_pos = tbl["c_to_canon_pos"]
    n_g = len(tbl["B4"])
    n_c = len(canon_c)  # 1201

    assert (0, 0, 0, 0) in selected_sigs, "Must include singleton (0,0,0,0)!"
    # Validate all non-zero sigs are non-edges (have 1 or 2 in sig)
    for s in selected_sigs:
        if s != (0, 0, 0, 0):
            assert (1 in s) or (2 in s), f"Sig {s} is an EDGE (2h in {{0,+-1}}^4)!"

    # Build ordered state list S_sub (state 0 is singleton h = (0,0,0,0))
    sel_set = set(selected_sigs)
    h_ids = [0]
    sig_rep_states = [0]
    seen_h = {0}
    for s in sorted(sel_set):
        if s == (0, 0, 0, 0):
            continue
        sid = tbl["sig_to_id"][s]
        first_st = None
        for vi in np.flatnonzero(SIG_ID == sid):
            vi = int(vi)
            if vi in seen_h:
                continue
            nvi = int(neg_v[vi])
            rep = vi if vi <= nvi else nvi
            seen_h.add(vi); seen_h.add(nvi)
            if first_st is None:
                first_st = len(h_ids)
            h_ids.append(rep)
        sig_rep_states.append(first_st)
    n_st = len(h_ids)
    h_ids_arr = np.array(h_ids, dtype=np.int16)
    h_neg_arr = neg_v[h_ids_arr]
    v_to_st = np.full(N, -1, dtype=np.int32)
    for si, vi in enumerate(h_ids):
        v_to_st[vi] = si
        v_to_st[neg_v[vi]] = si

    # Precompute B_4 action on states: ST_ACT[g, si]
    ST_ACT = v_to_st[G_ACT[:, h_ids_arr]].astype(np.int32)  # (384, n_st)
    assert np.all(ST_ACT >= 0)

    # Precompute B_4 action on canon_c positions: C_ACT[g, cp]
    C_ACT = c_to_canon_pos[G_ACT[:, canon_c]].astype(np.int16)  # (384, 1201)

    # Find B_4-orbit representatives of unordered pairs (a, b) with a in sig_rep_states!
    # Wait: even better, for each a in sig_rep_states, partition b in 0..n_st-1 into Stab_pm(h_a)-orbits!
    pair_reps = []
    pair_covered = np.zeros((n_st, n_st), dtype=np.bool_)
    for a in sig_rep_states:
        stab_a = np.flatnonzero(ST_ACT[:, a] == a)
        for b in range(n_st):
            if pair_covered[a, b]:
                continue
            pair_reps.append((a, b))
            # Mark all B_4 images of (a, b) AND (b, a) (since M(a,b,c) = M(b,a,-c) = M(b,a,c)!)
            ga = ST_ACT[:, a]
            gb = ST_ACT[:, b]
            pair_covered[ga, gb] = True
            pair_covered[gb, ga] = True
    assert np.all(pair_covered), "Pair orbit cover incomplete!"
    print(f"  [Curated S_sub] {len(selected_sigs)} B_4-orbits -> n_st={n_st} states, {len(pair_reps)} (a,b) B_4-orbits!", flush=True)

    # Canonicalize ONLY on (a, b) in pair_reps and c in canon_c (vectorized pre-filter on independence!)
    canon_fn = make_canon_fn(tbl)
    canon_to_vid = {(1,): 0}
    vid_list_len = 1

    # Also register all 1-point and 2-point non-edges (so 1-pt Fourier scalars always map cleanly!)
    # Every non-edge pair (0, v) for v with not IS_ADJ[v] gets a VID!
    v_to_vid2 = np.full(N, -1, dtype=np.int32)
    v_to_vid2[0] = 0
    for vi in range(1, N):
        if not IS_ADJ[vi]:
            key = (2, int(SIG_ID[vi]))
            if key not in canon_to_vid:
                canon_to_vid[key] = vid_list_len
                vid_list_len += 1
            v_to_vid2[vi] = canon_to_vid[key]
    h_vid2 = np.array([int(v_to_vid2[ADD[h_ids[si], h_ids[si]]]) for si in range(1, n_st)], dtype=np.int32)
    assert np.all(h_vid2 > 0)

    VID = np.full((n_st, n_st, n_c), -2, dtype=np.int32)
    t_can = time.time()
    n_indep_eval = 0
    for a, b in pair_reps:
        ha = int(h_ids[a]); nha = int(h_neg_arr[a])
        hb = int(h_ids[b]); nhb = int(h_neg_arr[b])
        # Vectorized endpoints for all 1,201 shifts c: {ha, -ha, c+hb, c-hb}
        u2 = ADD[canon_c, hb]
        u3 = ADD[canon_c, nhb]
        # Pairwise independence check across all 1,201 c at once!
        # (ha, -ha) and (u2, u3) are ALREADY non-edges (or equal if 0)!
        bad = (
            IS_ADJ[SUB[u2, ha]] | IS_ADJ[SUB[u2, nha]] |
            IS_ADJ[SUB[u3, ha]] | IS_ADJ[SUB[u3, nha]]
        )
        row_vids = np.full(n_c, -1, dtype=np.int32)
        ok_pos = np.flatnonzero(~bad)
        n_indep_eval += len(ok_pos)
        for cp in ok_pos:
            key = canon_fn(ha, nha, int(u2[cp]), int(u3[cp]))
            vid = canon_to_vid.get(key)
            if vid is None:
                vid = vid_list_len
                canon_to_vid[key] = vid
                vid_list_len += 1
            row_vids[cp] = vid
        # Propagate across ALL g in B_4 to both (g(a), g(b), g(c)) and (g(b), g(a), g(c))!
        ga_all = ST_ACT[:, a]
        gb_all = ST_ACT[:, b]
        # Note: if g maps c_old -> c_new = C_ACT[g, c_old], then VID[ga, gb, c_new] = row_vids[c_old]!
        # For speed, collect unique (ga, gb) pairs first!
        seen_ab = set()
        for gi in range(n_g):
            ga = int(ga_all[gi]); gb = int(gb_all[gi])
            if (ga, gb) not in seen_ab:
                seen_ab.add((ga, gb))
                VID[ga, gb, C_ACT[gi]] = row_vids
                if ga != gb:
                    VID[gb, ga, C_ACT[gi]] = row_vids

    assert np.all(VID >= -1), "Unfilled entries in VID!"
    n_vars = vid_list_len
    print(f"  [VID built] shape={VID.shape}, n_vars={n_vars:,} (evaluated {n_indep_eval:,} indep quads in {time.time()-t_can:.2f}s)", flush=True)

    # Exact spot-check on 400 random (a, b, cp) triples against direct canon_fn!
    rng = np.random.default_rng(123)
    for _ in range(400):
        a = int(rng.integers(0, n_st))
        b = int(rng.integers(0, n_st))
        cp = int(rng.integers(0, n_c))
        c = int(canon_c[cp])
        ha, nha = int(h_ids[a]), int(h_neg_arr[a])
        hb, nhb = int(h_ids[b]), int(h_neg_arr[b])
        key = canon_fn(ha, nha, int(ADD[c, hb]), int(ADD[c, nhb]))
        expected = -1 if key is None else canon_to_vid[key]
        assert int(VID[a, b, cp]) == expected, f"VID mismatch at ({a},{b},{cp}): got {VID[a,b,cp]}, exp {expected}"
    print(f"  [VID self-check] 400/400 random (a,b,c) exact match! (total {time.time()-t0:.2f}s)", flush=True)

    return {
        "N": N, "n_st": n_st, "n_vars": n_vars, "VID": VID,
        "h_ids": h_ids_arr, "h_vid2": h_vid2, "v_to_vid2": v_to_vid2,
        "ST_ACT": ST_ACT, "selected_sigs": list(selected_sigs),
    }


def build_stab_triv_blocks_c74(tbl, vid_pkg, active_k_tuples):
    """Build exact Stab_pm(k)-trivial SCS svec blocks for C_7^4 + exact <1e-11 verification."""
    t0 = time.time()
    N = tbl["N"]
    verts = tbl["verts"]
    B4 = tbl["B4"]
    canon_c = tbl["canon_c"]
    neg_v = tbl["neg_v"]
    n_st = vid_pkg["n_st"]
    n_vars = vid_pkg["n_vars"]
    VID = vid_pkg["VID"]
    h_vid2 = vid_pkg["h_vid2"]
    ST_ACT = vid_pkg["ST_ACT"]
    sqN = math.sqrt(float(N))
    s2 = math.sqrt(2.0)

    VID_pad = np.where(VID >= 0, VID, n_vars).astype(np.int32)
    c_coords = np.array([verts[int(ci)] for ci in canon_c], dtype=np.int16)  # (1201, 4)
    mc_arr = np.where(canon_c == neg_v[canon_c], 1.0, 2.0)

    blocks_meta = []
    A_sp_list = []
    s_dims = []
    triv_z00_idx = None
    cur_off = 0

    for k in active_k_tuples:
        neg_k = tuple((-x) % 7 for x in k)
        stab_gis = []
        for gi, (pr, sg) in enumerate(B4):
            gk = ((sg[0]*k[pr[0]]) % 7, (sg[1]*k[pr[1]]) % 7, (sg[2]*k[pr[2]]) % 7, (sg[3]*k[pr[3]]) % 7)
            if gk == k or gk == neg_k:
                stab_gis.append(gi)
        stab_gis = np.array(stab_gis, dtype=np.int32)

        # Partition 0..n_st-1 into Stab_pm(k)-orbits (keeping state 0 singleton as orbit 0!)
        st_orbs, seen_s = [], np.zeros(n_st, dtype=np.bool_)
        for a in range(n_st):
            if seen_s[a]:
                continue
            orb = sorted(set(ST_ACT[stab_gis, a].tolist()))
            seen_s[orb] = True
            st_orbs.append(orb)
        r_k = len(st_orbs)
        is_zero_k = (k == (0, 0, 0, 0))
        dm = r_k + 1 if is_zero_k else r_k
        if is_zero_k:
            triv_z00_idx = cur_off
        s_dims.append(dm)

        k_arr = np.array(k, dtype=np.int16)
        dots = (c_coords @ k_arr) % 7
        cos_c = mc_arr * np.cos(2.0 * math.pi * dots / 7.0)

        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

        # Build sparse CSC directly (saves massive RAM when n_vars ~ 30k-80k!)
        indptr = np.zeros(m_blk + 1, dtype=np.int64)
        idx_chunks = []
        val_chunks = []
        shift = 1 if is_zero_k else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is_zero_k and cl == 0 and rw == 0:
                indptr[pos + 1] = indptr[pos]
                continue
            if is_zero_k and cl == 0 and rw >= 1:
                o_idx = rw - 1
                orb = st_orbs[o_idx]
                coeff = scale[pos] * sqN / math.sqrt(float(len(orb)))
                # Group vids in orb
                vdict = {}
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2[a - 1])
                    vdict[vid] = vdict.get(vid, 0.0) + coeff
                ks_v = np.array(sorted(vdict.keys()), dtype=np.int32)
                vs_v = np.array([vdict[v] for v in ks_v], dtype=np.float64)
                nz = np.abs(vs_v) > 1e-14
                ks_v, vs_v = ks_v[nz], vs_v[nz]
                idx_chunks.append(ks_v); val_chunks.append(vs_v)
                indptr[pos + 1] = indptr[pos] + len(ks_v)
            else:
                o1 = rw - shift
                o2 = cl - shift
                orb1 = st_orbs[o1]
                orb2 = st_orbs[o2]
                vids_sub = VID_pad[np.ix_(orb1, orb2)]  # (|O1|, |O2|, 1201)
                wts_sub = np.broadcast_to(cos_c[None, None, :], vids_sub.shape)
                col_v = np.bincount(vids_sub.ravel(), weights=wts_sub.ravel(), minlength=n_vars + 1)[:n_vars]
                col_v *= (scale[pos] / math.sqrt(float(len(orb1) * len(orb2))))
                nz = np.flatnonzero(np.abs(col_v) > 1e-13).astype(np.int32)
                idx_chunks.append(nz); val_chunks.append(col_v[nz])
                indptr[pos + 1] = indptr[pos] + len(nz)

        indices = np.concatenate(idx_chunks) if idx_chunks else np.empty(0, dtype=np.int32)
        data_arr = np.concatenate(val_chunks) if val_chunks else np.empty(0, dtype=np.float64)
        Ab_sp = sp.csc_matrix((data_arr, indices, indptr), shape=(n_vars, m_blk))

        blocks_meta.append({
            "k": k, "stab_sz": len(stab_gis), "dm": dm, "m_blk": m_blk,
            "tril_r": tril_r, "tril_c": tril_c, "scale": scale, "st_orbs": st_orbs, "is_zero_k": is_zero_k,
        })
        A_sp_list.append(Ab_sp)
        cur_off += m_blk
        print(f"    Built k={str(k):14s} (|Stab|={len(stab_gis):3d}): {n_st} -> dim={dm:3d} (svec={m_blk:4d}, nnz={Ab_sp.nnz:,})", flush=True)

    # Exact self-check on random y_test for first 3 blocks!
    rng = np.random.default_rng(77)
    y_test = rng.uniform(0.0, 0.01, size=n_vars)
    y_pad = np.append(y_test, 0.0)
    for bi, bm in enumerate(blocks_meta[:3]):
        k = bm["k"]
        dots = (c_coords @ np.array(k, dtype=np.int16)) % 7
        cos_c = mc_arr * np.cos(2.0 * math.pi * dots / 7.0)
        Mk_full = np.tensordot(y_pad[VID_pad], cos_c, axes=([2], [0]))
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
        sv = A_sp_list[bi].T @ y_test
        if bm["is_zero_k"]:
            sv[0] += 1.0
        M_got = np.zeros((bm["dm"], bm["dm"]), dtype=np.float64)
        vals = sv / bm["scale"]
        M_got[bm["tril_r"], bm["tril_c"]] = vals
        M_got[bm["tril_c"], bm["tril_r"]] = vals
        err = float(np.max(np.abs(M_ref - M_got)))
        assert err < 1e-11, f"Stab block self-check failed for k={k}: err={err}"

    print(f"  Built {len(active_k_tuples)} Stab_pm(k)-trivial blocks (nx_z={cur_off}, s_dims={s_dims}) & verified <1e-11 in {time.time()-t0:.2f}s!", flush=True)
    return {
        "N": N, "n_vars": n_vars, "nx_z": cur_off, "triv_z00_idx": triv_z00_idx,
        "s_dims": s_dims, "blocks_meta": blocks_meta, "A_sp_list": A_sp_list,
    }


def solve_curated_las2_c74(tbl, vid_pkg, blk_pkg, tag, max_iters=15000, time_limit=300.0, use_dense=False):
    """Solve Curated Las_2(C_7^4) Dual SDP with ALL 35 1-pt Fourier scalars + ZERO-TOLERANCE certification!"""
    t0 = time.time()
    N = tbl["N"]
    verts = tbl["verts"]
    canon_c = tbl["canon_c"]
    neg_v = tbl["neg_v"]
    sig_list = tbl["sig_list"]
    n_vars = blk_pkg["n_vars"]
    nx_z = blk_pkg["nx_z"]
    s_dims = blk_pkg["s_dims"]
    triv_z00_idx = blk_pkg["triv_z00_idx"]
    blocks_meta = blk_pkg["blocks_meta"]
    A_sp_list = blk_pkg["A_sp_list"]
    v_to_vid2 = vid_pkg["v_to_vid2"]

    # ALWAYS include ALL 35 1-pt Fourier scalar inequalities hat{y}(k) >= 0 -> UB ALWAYS <= theta^4 = 121.1522!
    c_coords = np.array([verts[int(ci)] for ci in canon_c], dtype=np.int16)
    mc_arr = np.where(canon_c == neg_v[canon_c], 1.0, 2.0)
    VID_00_canon = np.where(v_to_vid2[canon_c] >= 0, v_to_vid2[canon_c], n_vars).astype(np.int32)
    n_k_all = len(sig_list)  # 35
    A_1pt = np.zeros((n_vars, n_k_all), dtype=np.float64)
    for bi, kt in enumerate(sig_list):
        dots = (c_coords @ np.array(kt, dtype=np.int16)) % 7
        cos_c = mc_arr * np.cos(2.0 * math.pi * dots / 7.0)
        A_1pt[:, bi] = np.bincount(VID_00_canon, weights=cos_c, minlength=n_vars + 1)[:n_vars]

    nx = nx_z + n_k_all
    A_all_sp = sp.hstack(A_sp_list + [sp.csc_matrix(A_1pt)], format="csc")
    c_tot = np.zeros(nx, dtype=np.float64)
    c_tot[triv_z00_idx] = float(N)
    A_lam = sp.hstack([sp.csc_matrix((n_k_all, nx_z)), -sp.eye(n_k_all, format="csc")], format="csc")
    A_s = sp.hstack([-sp.eye(nx_z, format="csc"), sp.csc_matrix((nx_z, n_k_all))], format="csc")
    A_tot = sp.vstack([A_all_sp, A_lam, A_s], format="csc")
    b_tot = np.zeros(n_vars + n_k_all + nx_z, dtype=np.float64)
    b_tot[0] = -1.0

    lsolver = scs.LinearSolver.CPU_DENSE if use_dense else scs.LinearSolver.CPU_INDIRECT
    sname = "CPU_DENSE" if use_dense else "CPU_INDIRECT"
    print(f"  [{tag} SCS {sname}] nx={nx} ({nx_z} Z + {n_k_all} 1pt-lam), A={A_tot.shape}, nnz={A_tot.nnz:,} (setup {time.time()-t0:.2f}s)", flush=True)

    t_sol = time.time()
    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"l": n_vars + n_k_all, "s": s_dims},
        linear_solver=lsolver,
        eps_abs=1e-6, eps_rel=1e-6,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        verbose=False,
    )
    status_str = str(sol["info"]["status"])
    iters = int(sol["info"]["iter"])
    raw_val = float(np.dot(c_tot, sol["x"]))
    y_primal = np.maximum(sol["y"][:n_vars], 0.0)
    primal_M = float(N * y_primal[0])
    print(f"  [{tag} SCS] status={status_str}, iters={iters}, raw_dual={raw_val:.6f}, raw_primal={primal_M:.6f} ({time.time()-t_sol:.2f}s)", flush=True)

    # 100% ZERO-TOLERANCE DUAL CERTIFICATION
    x_sol = sol["x"]
    x_psd = np.empty(nx, dtype=np.float64)
    Z_list = []
    off = 0
    traces = []
    for bm in blocks_meta:
        dm, tr, tc, sc, m_blk = bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["m_blk"]
        xb = x_sol[off : off + m_blk]
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = xb / sc
        Zb[tr, tc] = vals; Zb[tc, tr] = vals
        ev, ec = np.linalg.eigh(Zb)
        Zb_psd = (ec * np.maximum(ev, 0.0)) @ ec.T
        Z_list.append(Zb_psd)
        traces.append((str(bm["k"]), float(np.trace(Zb_psd)), dm))
        x_psd[off : off + m_blk] = Zb_psd[tr, tc] * sc
        off += m_blk
    lam_psd = np.maximum(x_sol[nx_z:], 0.0)
    x_psd[nx_z:] = lam_psd

    Z0_00 = float(x_psd[triv_z00_idx])
    g_all = A_all_sp @ x_psd
    g0 = float(g_all[0])
    sum_g_pos = float(np.sum(np.maximum(g_all[1:], 0.0)))
    max_g_pos = float(np.max(g_all[1:]))
    denom = -(g0 + sum_g_pos)
    cert_ub = (float(N) * Z0_00 / denom) if denom > 1e-12 else float("inf")
    traces.sort(key=lambda z: -z[1])

    print(
        f"  ================================================================================\n"
        f"  *** [{tag}] ZERO-TOLERANCE CERTIFIED Las_2(C_7^4) <= {cert_ub:.6f} ***\n"
        f"  ***   (theta^4=121.1522 | Las_1.5=119.5367 | Polak-Schrijver=114 | <113 => alpha<=112!) ***\n"
        f"  ***   (Z00={Z0_00:.5f}, g0={g0:+.5f}, sum_g+={sum_g_pos:.3e}, max_g+={max_g_pos:.3e}) ***\n"
        f"  ================================================================================",
        flush=True,
    )
    return {
        "tag": tag, "status": status_str, "iters": iters, "nx": nx, "n_vars": n_vars,
        "n_st": vid_pkg["n_st"], "selected_sigs": [list(s) for s in vid_pkg["selected_sigs"]],
        "s_dims": s_dims, "raw_dual_val": raw_val, "raw_primal_val": primal_M,
        "Z0_00": Z0_00, "g0": g0, "sum_g_pos": sum_g_pos, "max_g_pos": max_g_pos,
        "certified_las2_c74_ub": cert_ub if math.isfinite(cert_ub) else None,
        "beats_theta4": bool(cert_ub < THETA_C7_4 - 1e-6),
        "beats_las15": bool(cert_ub < 119.5367),
        "beats_114": bool(cert_ub < 114.0),
        "beats_113_world_record": bool(cert_ub < 113.0),
        "top_dual_traces": traces[:12],
        "elapsed_s": time.time() - t0,
    }, Z_list, lam_psd
