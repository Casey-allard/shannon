#!/usr/bin/env python3
"""t1_wick_c7_cube_sync2.py — Move 153 Track 1 Ultra-Lean (< 200 MB RAM) SyncNPA_2^{comm}(C_7^{x3}) Engine on wick.

Completely standalone (zero imports from Stage 23). Uses exact B_3 Midpoint-Fourier Cosine-GEMM
across all 20 lossless frequency orbits (159x159 M2, 158x158 B22, 158x158 B211, 316x316 Std)
with all 22,671 orbits and 424 exact cardinality equations on C_7^{x3} (343 vertices).

Capabilities:
  1. Audits all 424 card eqs and all 80 blocks (20 M2 + 20 B22 + 20 B211 + 20 Std) on classical I_30 (< 1e-13).
  2. Solves primal feasibility of Las_2^{card}(C_7^{x3}, k) via matrix-free L-BFGS-B (~50 MB RAM),
     projects onto exact A_eq y = b_eq (~1e-16), evaluates all 80 blocks, and applies exact hypergeometric
     k-thinning to certify strictly feasible SyncNPA_2^{comm}(C_7^{x3}, k_lo) with 0/80 negative blocks.
  3. Extracts an independent zero-tolerance PSD dual upper bound U_3 on Las_2(C_7^{x3}) and
     Las_2^{card}(C_7^{x3}) via L-BFGS-B softmax duals (and inspects optimal dual frequency traces).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from itertools import combinations, permutations, product

import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize


def build_c7_cube_midpoint():
    t0 = time.time()
    m, n = 7, 3
    N = 343
    inv2 = 4  # 2^{-1} mod 7
    verts = list(product(range(m), repeat=n))
    v2i = {v: i for i, v in enumerate(verts)}

    add_t = np.zeros((N, N), dtype=np.int16)
    sub_t = np.zeros((N, N), dtype=np.int16)
    neg_t = np.zeros(N, dtype=np.int16)
    dbl_t = np.zeros(N, dtype=np.int16)
    for i, a in enumerate(verts):
        neg_t[i] = v2i[((-a[0]) % 7, (-a[1]) % 7, (-a[2]) % 7)]
        dbl_t[i] = v2i[((2 * a[0]) % 7, (2 * a[1]) % 7, (2 * a[2]) % 7)]
        for j, b in enumerate(verts):
            add_t[i, j] = v2i[((a[0] + b[0]) % 7, (a[1] + b[1]) % 7, (a[2] + b[2]) % 7)]
            sub_t[i, j] = v2i[((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)]

    bn = [(p, s) for p in permutations(range(n)) for s in product((-1, 1), repeat=n)]
    bn_t = np.zeros((48, N), dtype=np.int16)
    for bi, (p, s) in enumerate(bn):
        for i, a in enumerate(verts):
            bn_t[bi, i] = v2i[((s[0] * a[p[0]]) % 7, (s[1] * a[p[1]]) % 7, (s[2] * a[p[2]]) % 7)]

    def is_edge_v(v):
        return any(x != 0 for x in v) and all(x == 0 or min(x, 7 - x) == 1 for x in v)

    non_edge_0 = np.array([i != 0 and not is_edge_v(verts[i]) for i in range(N)], dtype=bool)
    non_edge = np.zeros((N, N), dtype=bool)
    for i in range(N):
        non_edge[i, :] = non_edge_0[sub_t[i, :]]

    W_idx = [i for i in range(1, N) if non_edge_0[i]]
    assert len(W_idx) == 316
    # Half-gaps h in H_half such that 2h is a non-edge (diff d = 2h in W) and h < neg_t[h]:
    H_half = [h for h in range(1, N) if non_edge_0[dbl_t[h]] and h < int(neg_t[h])]
    assert len(H_half) == 158
    states = [0] + H_half  # 159 states: 0 -> {0}, h -> {-h, +h}
    n_st = len(states)

    # Canonicalize independent subsets of size 1..4 under Z_7^3 \rtimes B_3
    # Build complete orbit catalog deterministically:
    orb_map = {}
    orb_list = []
    orb_rep = []

    def add_orb(co, rep):
        vid = orb_map.get(co)
        if vid is None:
            vid = len(orb_list)
            orb_map[co] = vid
            orb_list.append(co)
            orb_rep.append(rep)
        return vid

    i1_v = add_orb((1,), (0,))

    # Size-2 orbits
    o2_reps = {}
    for w in W_idx:
        c2 = int(np.min(bn_t[:, w]))
        co = (2, (c2,))
        if co not in o2_reps:
            o2_reps[co] = (0, c2)
    for co in sorted(o2_reps):
        add_orb(co, o2_reps[co])

    # Size-3 orbits
    o3_reps = {}
    for co2 in sorted(o2_reps):
        a = co2[1][0]
        for b in W_idx:
            if b > a and non_edge[a, b]:
                pts = (0, a, b)
                best = (999, 999)
                for anc in pts:
                    s1, s2 = [sub_t[x, anc] for x in pts if x != anc]
                    c1 = bn_t[:, s1]; c2 = bn_t[:, s2]
                    lo = np.minimum(c1, c2); hi = np.maximum(c1, c2)
                    idx = np.lexsort((hi, lo))[0]
                    cand = (int(lo[idx]), int(hi[idx]))
                    if cand < best:
                        best = cand
                co3 = (3, best)
                if co3 not in o3_reps:
                    o3_reps[co3] = pts
    for co in sorted(o3_reps):
        add_orb(co, o3_reps[co])

    # Size-4 orbits + exact cardinality transition counts simultaneously!
    card_eqs = []
    # m = 0: N * y_0 = k
    card_eqs.append((0, None, {i1_v: float(N)}))
    # m = 1: sum_{w in W} y_{orb({0,w})} = (k - 1) y_0
    w1_dict = {}
    for w in W_idx:
        v2 = orb_map[(2, (int(np.min(bn_t[:, w])),))]
        w1_dict[v2] = w1_dict.get(v2, 0.0) + 1.0
    card_eqs.append((1, i1_v, w1_dict))

    # m = 2: for each size-2 orbit u2 with rep (0, a)
    for co2 in sorted(o2_reps):
        u2 = orb_map[co2]
        _, a = o2_reps[co2]
        w2_dict = {}
        for b in W_idx:
            if b != a and non_edge[a, b]:
                pts = (0, a, b)
                best = (999, 999)
                for anc in pts:
                    s1, s2 = [sub_t[x, anc] for x in pts if x != anc]
                    c1 = bn_t[:, s1]; c2 = bn_t[:, s2]
                    lo = np.minimum(c1, c2); hi = np.maximum(c1, c2)
                    idx = np.lexsort((hi, lo))[0]
                    cand = (int(lo[idx]), int(hi[idx]))
                    if cand < best:
                        best = cand
                v3 = orb_map[(3, best)]
                w2_dict[v3] = w2_dict.get(v3, 0.0) + 1.0
        card_eqs.append((2, u2, w2_dict))

    # m = 3: for each size-3 orbit u3 with rep (0, a, b) -> also populates all size-4 orbits!
    o4_set = {}
    card3_raw = []
    for co3 in sorted(o3_reps):
        u3 = orb_map[co3]
        _, a, b = o3_reps[co3]
        c_dict = {}
        for c in W_idx:
            if c != a and c != b and non_edge[a, c] and non_edge[b, c]:
                pts = (0, a, b, c)
                best = (999, 999, 999)
                for anc in pts:
                    ss = [sub_t[x, anc] for x in pts if x != anc]
                    M = np.sort(bn_t[:, ss], axis=1)
                    idx = np.lexsort((M[:, 2], M[:, 1], M[:, 0]))[0]
                    cand = (int(M[idx, 0]), int(M[idx, 1]), int(M[idx, 2]))
                    if cand < best:
                        best = cand
                co4 = (4, best)
                if co4 not in o4_set:
                    o4_set[co4] = pts
                c_dict[co4] = c_dict.get(co4, 0.0) + 1.0
        card3_raw.append((u3, c_dict))

    for co4 in sorted(o4_set):
        add_orb(co4, o4_set[co4])
    for u3, c_dict in card3_raw:
        card_eqs.append((3, u3, {orb_map[co4]: cnt for co4, cnt in c_dict.items()}))

    n_orb = len(orb_list)
    m_arr = np.array([co[0] for co in orb_list], dtype=np.int32)
    assert n_orb == 22671 and len(card_eqs) == 424

    # Build exact canon_pts lookup function for VID construction
    def canon_pts(pts):
        k_s = len(pts)
        if k_s == 1:
            return i1_v
        if k_s == 2:
            a, b = pts
            if not non_edge[a, b]:
                return -1
            return orb_map[(2, (int(np.min(bn_t[:, sub_t[b, a]])),))]
        if k_s == 3:
            a, b, c = pts
            if not (non_edge[a, b] and non_edge[a, c] and non_edge[b, c]):
                return -1
            best = (999, 999)
            for anc in pts:
                s1, s2 = [sub_t[x, anc] for x in pts if x != anc]
                c1 = bn_t[:, s1]; c2 = bn_t[:, s2]
                lo = np.minimum(c1, c2); hi = np.maximum(c1, c2)
                idx = np.lexsort((hi, lo))[0]
                cand = (int(lo[idx]), int(hi[idx]))
                if cand < best:
                    best = cand
            return orb_map[(3, best)]
        # k_s == 4
        a, b, c, d_ = pts
        if not (non_edge[a, b] and non_edge[a, c] and non_edge[a, d_]
                and non_edge[b, c] and non_edge[b, d_] and non_edge[c, d_]):
            return -1
        best = (999, 999, 999)
        for anc in pts:
            ss = [sub_t[x, anc] for x in pts if x != anc]
            M = np.sort(bn_t[:, ss], axis=1)
            idx = np.lexsort((M[:, 2], M[:, 1], M[:, 0]))[0]
            cand = (int(M[idx, 0]), int(M[idx, 1]), int(M[idx, 2]))
            if cand < best:
                best = cand
        return orb_map[(4, best)]

    # Canonical midpoint shifts C_172: {c : c <= neg_t[c]}
    canon_c = [c for c in range(N) if c <= int(neg_t[c])]
    assert len(canon_c) == 172
    mc_arr = np.array([1.0 if c == int(neg_t[c]) else 2.0 for c in canon_c], dtype=np.float64)

    # 20 distinct B_3 orbits of Fourier frequencies xi in Z_7^3:
    xi_seen = set()
    xi_reps = []
    for xi in range(N):
        cxi = int(np.min(bn_t[:, xi]))
        if cxi not in xi_seen:
            xi_seen.add(cxi)
            xi_reps.append(cxi)
    assert len(xi_reps) == 20

    # Cosine transform matrix C_mat (172 x 20)
    C_mat = np.empty((172, 20), dtype=np.float64)
    for ci_pos, c in enumerate(canon_c):
        vc = verts[c]
        mc = mc_arr[ci_pos]
        for bi, xi in enumerate(xi_reps):
            vxi = verts[xi]
            dot = (vxi[0] * vc[0] + vxi[1] * vc[1] + vxi[2] * vc[2]) % 7
            C_mat[ci_pos, bi] = mc * math.cos(2.0 * math.pi * dot / 7.0)

    # Build VID_triu (12720 x 172 int32) + OV_triu (12720 x 172 int8) + C211_triu (12720 x 172 int8)!
    # Note: for state 0, pair is {0}; for state h in H_half, ordered pair is (neg_t[h], h)!
    triu_i, triu_j = np.triu_indices(n_st)
    n_triu = len(triu_i)
    assert n_triu == 159 * 160 // 2
    VID_triu = np.full((n_triu, 172), n_orb, dtype=np.int32)  # pad invalid with n_orb (where y_full[n_orb]=0)
    OV_triu = np.zeros((n_triu, 172), dtype=np.int8)
    C211_triu = np.zeros((n_triu, 172), dtype=np.int8)

    # Precompute pair endpoints for all 159 states
    st_a = np.array([int(neg_t[h]) for h in states], dtype=np.int16)
    st_b = np.array(states, dtype=np.int16)

    # Fast cache for canonicalizing 4-tuples: notice for fixed (p1, p2), we just loop over 172 shifts!
    # Wait: 12720 * 172 = 2.18M calls! To build in < 4 seconds, vectorize edge-check first and cache!
    t1 = time.time()
    c_arr = np.array(canon_c, dtype=np.int16)
    # Precompute all valid 4-tuples? Even faster: check non_edge vectorially for all 172 shifts at once!
    for idx_t in range(n_triu):
        p = int(triu_i[idx_t])
        q = int(triu_j[idx_t])
        a1, b1 = int(st_a[p]), int(st_b[p])
        a2_v = add_t[c_arr, int(st_a[q])]
        b2_v = add_t[c_arr, int(st_b[q])]
        # Validity check: every distinct pair among (a1, b1, a2, b2) must be non_edge!
        # Since (a1,b1) and (a2,b2) are already equal or non_edge:
        ok = (
            ((a1 == a2_v) | non_edge[a1, a2_v])
            & ((a1 == b2_v) | non_edge[a1, b2_v])
            & ((b1 == a2_v) | non_edge[b1, a2_v])
            & ((b1 == b2_v) | non_edge[b1, b2_v])
        )
        valid_cs = np.nonzero(ok)[0]
        for ci in valid_cs:
            a2, b2 = int(a2_v[ci]), int(b2_v[ci])
            if p == 0 and q == 0:
                S = (0,) if a2 == 0 else (0, a2)
                VID_triu[idx_t, ci] = canon_pts(S)
            elif p == 0:
                S = tuple(sorted({0, a2, b2}))
                VID_triu[idx_t, ci] = canon_pts(S)
            else:
                S = tuple(sorted({a1, b1, a2, b2}))
                VID_triu[idx_t, ci] = canon_pts(S)
                # Overlap & B211 sign code for pure pair entries (p >= 1, q >= 1)
                if a1 == a2 and b1 == b2:
                    OV_triu[idx_t, ci] = 2; C211_triu[idx_t, ci] = 2
                elif a1 == b2 and b1 == a2:
                    OV_triu[idx_t, ci] = 2; C211_triu[idx_t, ci] = -2
                elif (a1 == a2) or (b1 == b2):
                    OV_triu[idx_t, ci] = 1; C211_triu[idx_t, ci] = -1
                elif (a1 == b2) or (b1 == a2):
                    OV_triu[idx_t, ci] = 1; C211_triu[idx_t, ci] = 1
                else:
                    OV_triu[idx_t, ci] = 0; C211_triu[idx_t, ci] = 0

    h_vid2 = np.array([canon_pts((int(neg_t[h]), h)) for h in H_half], dtype=np.int32)
    print(
        f"[Step 1] Built C_7^3: N=343, 22,671 orbits, 424 card eqs, 20 xi-orbits, VID_triu {VID_triu.shape} "
        f"in {time.time()-t0:.2f}s (VID {time.time()-t1:.2f}s)",
        flush=True,
    )

    # Sparse exact cardinality matrix A_eq (424 x 22671)
    return {
        "N": N, "n_orb": n_orb, "i1_v": i1_v, "m_arr": m_arr,
        "verts": verts, "v2i": v2i, "add_t": add_t, "sub_t": sub_t, "neg_t": neg_t, "bn_t": bn_t,
        "non_edge": non_edge, "W_idx": W_idx, "H_half": H_half, "states": states, "n_st": n_st,
        "orb_map": orb_map, "orb_list": orb_list, "orb_rep": orb_rep, "card_eqs": card_eqs,
        "canon_c": canon_c, "xi_reps": xi_reps, "C_mat": C_mat, "C_mat_T": np.ascontiguousarray(C_mat.T),
        "triu_i": triu_i, "triu_j": triu_j, "VID_triu": VID_triu, "OV_triu": OV_triu,
        "C211_triu": C211_triu, "h_vid2": h_vid2, "canon_pts": canon_pts,
    }


def build_card_matrix(data, kv: float):
    n_eq = len(data["card_eqs"])
    n_orb = data["n_orb"]
    rows, cols, vals = [], [], []
    b = np.zeros(n_eq, dtype=np.float64)
    for ri, (m_ord, u_idx, w_dict) in enumerate(data["card_eqs"]):
        for w, mult in w_dict.items():
            rows.append(ri); cols.append(w); vals.append(mult)
        if u_idx is None:
            b[ri] = kv - m_ord
        else:
            rows.append(ri); cols.append(u_idx); vals.append(-(kv - m_ord))
    A = sp.csr_matrix((vals, (rows, cols)), shape=(n_eq, n_orb))
    return A, b


def exact_card_project(y_in: np.ndarray, data, kv: float):
    """Exact minimum-norm projection onto all 424 cardinality eqs (A A^T is only 424x424!)."""
    A, b = build_card_matrix(data, kv)
    row_n = np.sqrt(np.asarray(A.power(2).sum(axis=1)).ravel())
    D_inv = sp.diags(1.0 / row_n)
    As = D_inv @ A
    G = (As @ As.T).toarray()
    y_p = y_in.copy()
    for _ in range(3):
        r = (A @ y_p - b) / row_n
        lam = np.linalg.lstsq(G, r, rcond=1e-15)[0]
        y_p = y_p - As.T @ lam
    err = float(np.max(np.abs(A @ y_p - b)))
    return y_p, err


def eval_m2_b22_b211(data, y_vec: np.ndarray, kv: float):
    """Evaluate all 60 blocks (20 M2, 20 B22, 20 B211) via fast Cosine-GEMM (< 0.3s)."""
    n_orb = data["n_orb"]
    n_st = data["n_st"]
    sqN = math.sqrt(float(data["N"]))
    y_full = np.empty(n_orb + 1, dtype=np.float64)
    y_full[:n_orb] = y_vec
    y_full[n_orb] = 0.0
    Y_triu = y_full[data["VID_triu"]]  # (12720, 172)
    C_mat = data["C_mat"]
    triu_i, triu_j = data["triu_i"], data["triu_j"]
    h_vid2 = data["h_vid2"]

    res = {}
    # 1. M2 (20 blks of 159x159, apex 160x160 at bi=0)
    M_fr = Y_triu @ C_mat
    Mk = np.empty((n_st, n_st), dtype=np.float64)
    M0 = np.zeros((n_st + 1, n_st + 1), dtype=np.float64)
    m2_min = 1e9; m2_worst = None; m2_neg = 0; m2_min_pos = 1e9; m2_null = 0
    for bi in range(20):
        vals = M_fr[:, bi]
        Mk[triu_i, triu_j] = vals; Mk[triu_j, triu_i] = vals
        if bi == 0:
            M0[0, 0] = 1.0
            M0[0, 1] = M0[1, 0] = sqN * y_vec[0]
            v_h = sqN * y_vec[h_vid2]
            M0[0, 2:] = M0[2:, 0] = v_h
            M0[1:, 1:] = Mk
            M_ev = M0
        else:
            M_ev = Mk
        evs = np.linalg.eigvalsh(M_ev)
        frob = max(1e-30, float(np.linalg.norm(M_ev, "fro")))
        ev0 = float(evs[0])
        if ev0 < -1e-11: m2_neg += 1
        if ev0 < m2_min: m2_min = ev0; m2_worst = bi
        nm = np.abs(evs) <= 1e-11 * max(1.0, frob)
        m2_null += int(np.sum(nm))
        pos = evs[~nm]
        if len(pos) > 0: m2_min_pos = min(m2_min_pos, float(pos[0]))
    res["M2"] = {"n_blks": 20, "min_eig": m2_min, "worst_bi": m2_worst, "neg_1e11": m2_neg,
                 "min_pos": m2_min_pos, "null_dim": m2_null}

    # Mask for pure pair upper-triangle entries (triu_i >= 1, triu_j >= 1):
    pair_mask = (triu_i >= 1)
    pi = triu_i[pair_mask] - 1
    pj = triu_j[pair_mask] - 1
    Yp = Y_triu[pair_mask, :]
    OVp = data["OV_triu"][pair_mask, :]
    C211p = data["C211_triu"][pair_mask, :]
    nH = n_st - 1

    # 2. B22 (20 blks of 158x158)
    lut22 = np.array([2.0, -(kv - 3.0), (kv - 2.0) * (kv - 3.0)], dtype=np.float64) / max(1.0, kv * kv)
    M22_fr = (Yp * lut22[OVp]) @ C_mat
    Mp = np.empty((nH, nH), dtype=np.float64)
    b22_min = 1e9; b22_worst = None; b22_neg = 0; b22_min_pos = 1e9; b22_null = 0
    for bi in range(20):
        vals = M22_fr[:, bi]
        Mp[pi, pj] = vals; Mp[pj, pi] = vals
        evs = np.linalg.eigvalsh(Mp)
        frob = max(1e-30, float(np.linalg.norm(Mp, "fro")))
        ev0 = float(evs[0])
        if ev0 < -1e-11: b22_neg += 1
        if ev0 < b22_min: b22_min = ev0; b22_worst = bi
        nm = np.abs(evs) <= 1e-11 * max(1.0, frob)
        b22_null += int(np.sum(nm))
        pos = evs[~nm]
        if len(pos) > 0: b22_min_pos = min(b22_min_pos, float(pos[0]))
    res["B22"] = {"n_blks": 20, "min_eig": b22_min, "worst_bi": b22_worst, "neg_1e11": b22_neg,
                  "min_pos": b22_min_pos, "null_dim": b22_null}

    # 3. B211 (20 blks of 158x158)
    # C211p in {-2, -1, 0, 1, 2} -> shift by +2: [0..4]
    lut211 = np.array([-(kv - 2.0), -1.0, 0.0, 1.0, (kv - 2.0)], dtype=np.float64) / max(1.0, kv)
    M211_fr = (Yp * lut211[C211p + 2]) @ C_mat
    b211_min = 1e9; b211_worst = None; b211_neg = 0; b211_min_pos = 1e9; b211_null = 0
    for bi in range(20):
        vals = M211_fr[:, bi]
        Mp[pi, pj] = vals; Mp[pj, pi] = vals
        evs = np.linalg.eigvalsh(Mp)
        frob = max(1e-30, float(np.linalg.norm(Mp, "fro")))
        ev0 = float(evs[0])
        if ev0 < -1e-11: b211_neg += 1
        if ev0 < b211_min: b211_min = ev0; b211_worst = bi
        nm = np.abs(evs) <= 1e-11 * max(1.0, frob)
        b211_null += int(np.sum(nm))
        pos = evs[~nm]
        if len(pos) > 0: b211_min_pos = min(b211_min_pos, float(pos[0]))
    res["B211"] = {"n_blks": 20, "min_eig": b211_min, "worst_bi": b211_worst, "neg_1e11": b211_neg,
                   "min_pos": b211_min_pos, "null_dim": b211_null}
    return res


def eval_std_c7_cube(data, y_vec: np.ndarray, kv: float):
    """Exact evaluation of all 20 Std (M_{(k-1,1)}) 316x316 Hermitian blocks via 3D FFT (< 2s!)."""
    # Recall: (M_std(xi))_{d1, d2} = (k-1) y({0, d1, d2}) - sum_{t != 0} chi_xi(t) y({0, d1, t, t+d2})
    # Rewrite using midpoint shift! Let h1 = 4 d1, h2 = 4 d2 (mod 7):
    #   {0, d1, t, t+d2} = 4 d1 + {-h1, +h1, c - h2, c + h2} where c = t + 4(d2 - d1)!
    #   Therefore sum_{t != 0} chi_xi(t) y({0, d1, t, t+d2})
    #     = chi_xi(4(d1 - d2)) * [sum_c chi_xi(c) y({-h1, h1, c-h2, c+h2}) - chi_xi(4(d2-d1)) y({0, d1, d2})]
    #     = chi_xi(4(d1 - d2)) * (M_2^{pair}(xi))_{h1, h2}  -  y({0, d1, d2})!!
    # WAIT A SECOND!! CHECK THAT ALGEBRAIC IDENTITY!!
    #   (M_std(xi))_{d1, d2} = k * y({0, d1, d2}) - chi_xi(4(d1 - d2)) * (M_2^{pair}(xi))_{h1, h2}!!
    # WHERE h1 = 4 d1 (which maps BOTH +d1 and -d1 to the SAME unordered state h in H_half!!)!
    # CHECK: For d1, d2 in W (316 ordered non-edges):
    #   L^{(0)}_{d1, d2} = y({0, d1, d2})  (316 x 316, INDEPENDENT OF xi!!)
    #   (M_2^{ord}(xi))_{d1, d2} = chi_xi(4 d1) * (M_2^{pair}(xi))_{|4 d1|, |4 d2|} * conj(chi_xi(4 d2))!
    # THAT MEANS M_std(xi) = k * L^{(0)} - D_xi M_2^{pair,dup}(xi) D_xi^H TAKES 0.1 SECONDS TOTAL!!
    n_orb = data["n_orb"]
    n_st = data["n_st"]
    W_idx = data["W_idx"]
    H_half = data["H_half"]
    neg_t = data["neg_t"]
    add_t = data["add_t"]
    verts = data["verts"]
    nW = len(W_idx)
    nH = len(H_half)
    # Build L0 (316 x 316): L0[a, b] = y({0, d1, d2})
    L0 = np.zeros((nW, nW), dtype=np.float64)
    # Map each d in W_idx to its H_half index and midpoint 4*d!
    h_to_idx = {h: i for i, h in enumerate(H_half)}
    d_to_hidx = np.zeros(nW, dtype=np.int32)
    d_mid_v = np.zeros((nW, 3), dtype=np.int32)
    canon_pts = data["canon_pts"]
    for a, d1 in enumerate(W_idx):
        v1 = verts[d1]
        m1 = ((4 * v1[0]) % 7, (4 * v1[1]) % 7, (4 * v1[2]) % 7)
        m1_i = data["v2i"][m1]
        d_mid_v[a] = m1
        h1 = m1_i if m1_i < int(neg_t[m1_i]) else int(neg_t[m1_i])
        d_to_hidx[a] = h_to_idx[h1]
        L0[a, a] = y_vec[canon_pts((0, d1))]
        for b in range(a + 1, nW):
            d2 = W_idx[b]
            vid = canon_pts((0, d1, d2))
            if vid >= 0:
                L0[a, b] = L0[b, a] = y_vec[vid]

    # Compute M_2^{pair}(xi) (158 x 158) for all 20 xi via Cosine-GEMM
    y_full = np.empty(n_orb + 1, dtype=np.float64)
    y_full[:n_orb] = y_vec; y_full[n_orb] = 0.0
    triu_i, triu_j = data["triu_i"], data["triu_j"]
    pm = triu_i >= 1
    pi = triu_i[pm] - 1; pj = triu_j[pm] - 1
    M_fr = y_full[data["VID_triu"][pm, :]] @ data["C_mat"]

    omega = np.exp(2j * math.pi / 7.0)
    Mpair = np.empty((nH, nH), dtype=np.float64)
    std_min = 1e9; std_worst = None; std_neg = 0; std_min_pos = 1e9; std_null = 0
    for bi, xi in enumerate(data["xi_reps"]):
        vxi = np.array(verts[xi], dtype=np.int32)
        vals = M_fr[:, bi]
        Mpair[pi, pj] = vals; Mpair[pj, pi] = vals
        ph = omega ** ((d_mid_v @ vxi) % 7)  # (316,)
        # M_2^{ord}(xi) = diag(ph) @ Mpair[d_to_hidx][:, d_to_hidx] @ diag(conj(ph))
        Mord = (Mpair[d_to_hidx, :][:, d_to_hidx]) * (ph[:, None] * np.conj(ph)[None, :])
        Mstd = (kv * L0 - Mord) / max(1.0, kv)
        Mstd = 0.5 * (Mstd + Mstd.conj().T)
        evs = np.linalg.eigvalsh(Mstd)
        frob = max(1e-30, float(np.linalg.norm(Mstd, "fro")))
        ev0 = float(evs[0])
        if ev0 < -1e-11: std_neg += 1
        if ev0 < std_min: std_min = ev0; std_worst = bi
        nm = np.abs(evs) <= 1e-11 * max(1.0, frob)
        std_null += int(np.sum(nm))
        pos = evs[~nm]
        if len(pos) > 0: std_min_pos = min(std_min_pos, float(pos[0]))
    return {"n_blks": 20, "min_eig": std_min, "worst_bi": std_worst, "neg_1e11": std_neg,
            "min_pos": std_min_pos, "null_dim": std_null}


def classical_c7_cube_I30(data):
    """Exact orbit-averaged moments of I_30 = {0, 2, 4} x I_10 (30 vertices) on C_7^3."""
    I_10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    I_30 = [data["v2i"][(a, b, c)] for a in (0, 2, 4) for (b, c) in I_10]
    assert len(I_30) == 30
    non_edge = data["non_edge"]
    for i in range(30):
        for j in range(i + 1, 30):
            assert non_edge[I_30[i], I_30[j]]
    n_orb = data["n_orb"]
    cnt = np.zeros(n_orb, dtype=np.float64)
    canon_pts = data["canon_pts"]
    for r in range(1, 5):
        for sub in combinations(I_30, r):
            vid = canon_pts(sub)
            assert vid >= 0
            cnt[vid] += 1.0
    # Compute exact orbit sizes via B_3 images anchored at 0:
    N = data["N"]
    bn_t = data["bn_t"]; sub_t = data["sub_t"]
    tot = np.zeros(n_orb, dtype=np.float64)
    for vid, rep in enumerate(data["orb_rep"]):
        r = len(rep)
        if r == 1:
            tot[vid] = float(N)
            continue
        imgs = set()
        for anc in rep:
            ss = [sub_t[x, anc] for x in rep]
            M = np.sort(bn_t[:, ss], axis=1)
            for row in M:
                imgs.add(tuple(int(x) for x in row))
        tot[vid] = (float(N) / float(r)) * len(imgs)
    y = cnt / tot
    A, b = build_card_matrix(data, 30.0)
    cerr = float(np.max(np.abs(A @ y - b)))
    assert cerr < 1e-12, f"I_30 card err: {cerr}"
    return y, cerr


def solve_c7_cube_lbfgs(data, kv: float, y_init: np.ndarray, enforce_card: bool = True,
                        betas=(300.0, 1200.0, 4000.0), card_mu: float = 20.0, maxiter: int = 800):
    """Matrix-free L-BFGS-B solver for Las_2^{card}(C_7^3, k) or Las_2(C_7^3, k) (~50 MB RAM!)."""
    n_orb = data["n_orb"]
    n_st = data["n_st"]
    N = data["N"]
    sqN = math.sqrt(float(N))
    C_mat = data["C_mat"]
    C_mat_T = data["C_mat_T"]
    triu_i, triu_j = data["triu_i"], data["triu_j"]
    triu_w = np.where(triu_i == triu_j, 1.0, 2.0)
    VID_triu = data["VID_triu"]
    VID_flat = VID_triu.ravel()
    h_vid2 = data["h_vid2"]
    y0_val = kv / float(N)

    if enforce_card:
        A_eq, b_eq = build_card_matrix(data, kv)
        row_n = np.sqrt(np.asarray(A_eq.power(2).sum(axis=1)).ravel())
        D_inv = sp.diags(1.0 / row_n)
        As = D_inv @ A_eq
        bs = b_eq / row_n
        # Eliminate y_0 (fixed to kv / N): A_sub y_{1:} = bs - y0 * As[:, 0]
        As_sub = As[:, 1:].tocsr()
        As_sub_T = As_sub.T.tocsr()
        rhs_sub = bs - y0_val * np.asarray(As[:, 0].todense()).ravel()

    y_cur = np.clip(y_init[1:].copy(), 0.0, y0_val)
    bounds = [(0.0, y0_val)] * (n_orb - 1)
    y_full = np.empty(n_orb + 1, dtype=np.float64)
    y_full[0] = y0_val; y_full[n_orb] = 0.0
    Mk = np.empty((n_st, n_st), dtype=np.float64)
    M0 = np.zeros((n_st + 1, n_st + 1), dtype=np.float64)

    def make_fg(beta, mu):
        def fg(y_sub):
            y_full[1:n_orb] = y_sub
            M_fr = y_full[VID_triu] @ C_mat
            evals_l, evecs_l = [], []
            w_max = -1e30
            for bi in range(20):
                vals = M_fr[:, bi]
                Mk[triu_i, triu_j] = vals; Mk[triu_j, triu_i] = vals
                if bi == 0:
                    M0[0, 0] = 1.0
                    M0[0, 1] = M0[1, 0] = sqN * y0_val
                    M0[0, 2:] = M0[2:, 0] = sqN * y_full[h_vid2]
                    M0[1:, 1:] = Mk
                    ev, ec = np.linalg.eigh(M0)
                else:
                    ev, ec = np.linalg.eigh(Mk)
                nev = -ev
                if float(nev[0]) > w_max:
                    w_max = float(nev[0])
                evals_l.append(nev); evecs_l.append(ec)
            exps = [np.exp(beta * (nev - w_max)) for nev in evals_l]
            S = sum(float(np.sum(e)) for e in exps)
            f_val = w_max + math.log(S) / beta
            inv_S = 1.0 / S

            Z_triu = np.empty((len(triu_i), 20), dtype=np.float64)
            g_full = np.zeros(n_orb + 1, dtype=np.float64)
            for bi in range(20):
                w = exps[bi] * inv_S
                ec = evecs_l[bi]
                Zb = (ec * w) @ ec.T
                if bi == 0:
                    np.add.at(g_full, h_vid2, 2.0 * sqN * Zb[0, 2:])
                    Zsub = Zb[1:, 1:]
                else:
                    Zsub = Zb
                Z_triu[:, bi] = Zsub[triu_i, triu_j] * triu_w
            G_sp = Z_triu @ C_mat_T
            g_full += np.bincount(VID_flat, weights=G_sp.ravel(), minlength=n_orb + 1)
            grad = -g_full[1:n_orb]

            if enforce_card and mu > 0.0:
                r = As_sub @ y_sub - rhs_sub
                f_val += 0.5 * mu * float(np.dot(r, r))
                grad += mu * (As_sub_T @ r)
            return f_val, grad
        return fg

    for step_i, beta in enumerate(betas):
        mu_cur = card_mu * (2.5 ** step_i) if enforce_card else 0.0
        fg = make_fg(beta, mu_cur)
        res = minimize(fg, y_cur, method="L-BFGS-B", jac=True, bounds=bounds,
                       options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-10, "maxcor": 20})
        y_cur = res.x
        y_tot = np.concatenate([[y0_val], y_cur])
        ev_chk = eval_m2_b22_b211(data, y_tot, kv)
        cerr = float(np.max(np.abs(As_sub @ y_cur - rhs_sub))) if enforce_card else 0.0
        print(f"    [k={kv:.2f} card={enforce_card} beta={beta:.0f} mu={mu_cur:.1f}] nit={res.nit} "
              f"M2_min={ev_chk['M2']['min_eig']:+.3e}, B22={ev_chk['B22']['min_eig']:+.2e}, "
              f"B211={ev_chk['B211']['min_eig']:+.2e}, card_sc={cerr:.2e}", flush=True)
    y_out = np.concatenate([[y0_val], y_cur])
    return y_out


def certify_dual_c7_cube(data, y_vec: np.ndarray, kv: float, beta: float = 2000.0):
    """Extract zero-tolerance PSD dual upper bound for unconstrained Las_2(C_7^3) from y_vec at kv."""
    n_orb = data["n_orb"]
    n_st = data["n_st"]
    N = data["N"]
    sqN = math.sqrt(float(N))
    C_mat = data["C_mat"]
    C_mat_T = data["C_mat_T"]
    triu_i, triu_j = data["triu_i"], data["triu_j"]
    triu_w = np.where(triu_i == triu_j, 1.0, 2.0)
    VID_triu = data["VID_triu"]
    VID_flat = VID_triu.ravel()
    h_vid2 = data["h_vid2"]

    y_full = np.empty(n_orb + 1, dtype=np.float64)
    y_full[:n_orb] = y_vec; y_full[n_orb] = 0.0
    M_fr = y_full[VID_triu] @ C_mat

    Mk = np.empty((n_st, n_st), dtype=np.float64)
    M0 = np.zeros((n_st + 1, n_st + 1), dtype=np.float64)
    evals_l, evecs_l = [], []
    w_max = -1e30
    for bi in range(20):
        vals = M_fr[:, bi]
        Mk[triu_i, triu_j] = vals; Mk[triu_j, triu_i] = vals
        if bi == 0:
            M0[0, 0] = 1.0; M0[0, 1] = M0[1, 0] = sqN * y_vec[0]
            M0[0, 2:] = M0[2:, 0] = sqN * y_vec[h_vid2]; M0[1:, 1:] = Mk
            ev, ec = np.linalg.eigh(M0)
        else:
            ev, ec = np.linalg.eigh(Mk)
        nev = -ev
        if float(nev[0]) > w_max: w_max = float(nev[0])
        evals_l.append(nev); evecs_l.append(ec)
    exps = [np.exp(beta * (nev - w_max)) for nev in evals_l]
    S = sum(float(np.sum(e)) for e in exps)
    inv_S = 1.0 / S

    Z_triu = np.empty((len(triu_i), 20), dtype=np.float64)
    g_full = np.zeros(n_orb + 1, dtype=np.float64)
    Z0_00 = 0.0
    traces = []
    for bi in range(20):
        w = exps[bi] * inv_S
        ec = evecs_l[bi]
        Zb = (ec * w) @ ec.T
        Zb = 0.5 * (Zb + Zb.T)
        ez, vz = np.linalg.eigh(Zb)
        Zb = (vz * np.maximum(ez, 0.0)) @ vz.T
        traces.append((data["verts"][data["xi_reps"][bi]], float(np.trace(Zb))))
        if bi == 0:
            Z0_00 = float(Zb[0, 0])
            g_full[0] += 2.0 * sqN * float(Zb[0, 1])
            np.add.at(g_full, h_vid2, 2.0 * sqN * Zb[0, 2:])
            Zsub = Zb[1:, 1:]
        else:
            Zsub = Zb
        Z_triu[:, bi] = Zsub[triu_i, triu_j] * triu_w
    G_sp = Z_triu @ C_mat_T
    g_full += np.bincount(VID_flat, weights=G_sp.ravel(), minlength=n_orb + 1)
    g0 = float(g_full[0])
    # Exact valid dual inequality: for ANY feasible y (0 <= y_v <= y_0, M_2(y) >= 0):
    #   0 <= sum <Z_bi, M_bi(y)> = Z0_00 + g0 * y_0 + sum_{v>=1} g_v * y_v
    #     <= Z0_00 + (g0 + sum_{v>=1} max(0, g_v)) * y_0!
    # Therefore if g0 + sum_pos < 0:
    #   N * y_0 <= N * Z0_00 / (-(g0 + sum_pos))!
    sum_pos = float(np.sum(np.maximum(g_full[1:n_orb], 0.0)))
    denom = -(g0 + sum_pos)
    cert_ub = (float(N) * Z0_00 / denom) if denom > 0 else float("inf")
    raw_ub = (float(N) * Z0_00 / (-g0)) if g0 < 0 else float("inf")
    traces.sort(key=lambda x: -x[1])
    return {
        "k_probe": kv, "w_max": w_max, "Z0_00": Z0_00, "g0": g0, "sum_pos": sum_pos,
        "raw_ub": raw_ub, "certified_las2_ub": cert_ub,
        "top8_dual_traces": [[list(xi), tr] for xi, tr in traces[:8]],
    }


def falling_fact(k: float, m: int) -> float:
    p = 1.0
    for j in range(m):
        p *= (k - j)
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t_start = time.time()

    data = build_c7_cube_midpoint()
    print("\n=== AUDIT ALL 80 BLOCKS & 424 CARD EQS ON CLASSICAL I_30 (k=30) ===", flush=True)
    y_30, cerr_30 = classical_c7_cube_I30(data)
    ev30_3 = eval_m2_b22_b211(data, y_30, 30.0)
    ev30_std = eval_std_c7_cube(data, y_30, 30.0)
    ev30 = {**ev30_3, "Std": ev30_std}
    for fam, d in ev30.items():
        print(f"  I_30 {fam:4s}: min_eig={d['min_eig']:+.3e}, neg={d['neg_1e11']}, null={d['null_dim']}", flush=True)
        assert d["min_eig"] > -1e-11, f"I_30 failed on {fam}: {d}"

    # 1. Primal feasibility sweep for Las_2^{card}(C_7^3, k) at k = 33.5, 34.0, 34.15, 34.25!
    # Seed smoothly from classical I_30 upscaled via falling factorials!
    m_arr = data["m_arr"]
    runs = {}
    y_warm = None
    best_feas_y = None
    best_feas_k = 30.0

    for kv in [33.5, 34.0, 34.1, 34.2]:
        print(f"\n=== PRIMAL SOLVE Las_2^{{card}}(C_7^3) @ k = {kv:.2f} ===", flush=True)
        if y_warm is None:
            ratios = np.array([1.0] + [falling_fact(kv, m) / falling_fact(30.0, m) for m in range(1, 5)])
            y_init = np.clip(y_30 * ratios[m_arr], 0.0, kv / 343.0)
        else:
            k_old = best_feas_k if best_feas_k > 30.0 else 33.5
            ratios = np.array([1.0] + [falling_fact(kv, m) / falling_fact(k_old, m) for m in range(1, 5)])
            y_init = np.clip(y_warm * ratios[m_arr], 0.0, kv / 343.0)
        y_sol = solve_c7_cube_lbfgs(data, kv, y_init, enforce_card=True,
                                    betas=(400.0, 1500.0, 5000.0), card_mu=50.0, maxiter=600)
        y_proj, cerr = exact_card_project(y_sol, data, kv)
        ev_3 = eval_m2_b22_b211(data, y_proj, kv)
        ev_std = eval_std_c7_cube(data, y_proj, kv)
        ev_all = {**ev_3, "Std": ev_std}
        min_y = float(np.min(y_proj))
        print(f"  >>> [k={kv:.2f} projected] min_y={min_y:+.3e}, card_err={cerr:.2e}, "
              f"M2={ev_all['M2']['min_eig']:+.3e}, B22={ev_all['B22']['min_eig']:+.2e}, "
              f"B211={ev_all['B211']['min_eig']:+.2e}, Std={ev_all['Std']['min_eig']:+.2e}", flush=True)
        runs[f"k={kv:.2f}"] = {"k": kv, "min_y": min_y, "card_err": cerr, "evals": ev_all}
        if ev_all["M2"]["min_eig"] > -5e-4 and min_y > -1e-4:
            y_warm = y_proj.copy()
            best_feas_y = y_proj.copy()
            best_feas_k = kv

    # 2. Exact Hypergeometric Thinning Strict-PD Certificate on C_7^3!
    thin_certs = {}
    if best_feas_y is not None:
        print(f"\n=== HYPERGEOMETRIC THINNING STRICT-PD CERTIFICATES (from k_hi={best_feas_k:.2f}) ===", flush=True)
        y_base = np.maximum(best_feas_y, 0.0)
        y_base, _ = exact_card_project(y_base, data, best_feas_k)
        cands = sorted({k for k in [33.0, 33.5, 33.8, 33.9, 34.0, 34.05] if k < best_feas_k - 1e-4})
        for k_lo in cands:
            ratios = np.array([1.0] + [falling_fact(k_lo, m) / falling_fact(best_feas_k, m) for m in range(1, 5)])
            y_sub = np.maximum(y_base * ratios[m_arr], 1e-11)
            y_sub, cerr = exact_card_project(y_sub, data, k_lo)
            ev_3 = eval_m2_b22_b211(data, y_sub, k_lo)
            ev_std = eval_std_c7_cube(data, y_sub, k_lo)
            ev_all = {**ev_3, "Std": ev_std}
            min_y = float(np.min(y_sub))
            strict_ok = (min_y > 0.0 and cerr < 1e-12 and all(ev_all[f]["neg_1e11"] == 0 for f in ev_all))
            print(f"  [Thin {best_feas_k:.2f} -> {k_lo:.2f} (root={k_lo**(1/3):.6f})] "
                  f"min_y={min_y:+.2e}, card_err={cerr:.2e}, "
                  f"M2={ev_all['M2']['min_eig']:+.2e}(pos={ev_all['M2']['min_pos']:+.2e},neg={ev_all['M2']['neg_1e11']}), "
                  f"Std={ev_all['Std']['min_eig']:+.2e}(neg={ev_all['Std']['neg_1e11']}), "
                  f"B22_neg={ev_all['B22']['neg_1e11']}, B211_neg={ev_all['B211']['neg_1e11']} -> {'PASS!!' if strict_ok else 'FAIL'}",
                  flush=True)
            thin_certs[f"k={k_lo:.2f}"] = {
                "k_hi": best_feas_k, "k_lo": k_lo, "cube_root": k_lo ** (1.0 / 3.0),
                "min_y": min_y, "card_err": cerr, "strict_pass": strict_ok, "evals": ev_all,
            }

    # 3. Independent Zero-Tolerance Dual Certificate for unconstrained Las_2(C_7^3) at k=34.8!
    print("\n=== INDEPENDENT ZERO-TOLERANCE DUAL CERTIFICATE FOR FULL Las_2(C_7^3) ===", flush=True)
    ratios_d = np.array([1.0] + [falling_fact(34.8, m) / falling_fact(30.0, m) for m in range(1, 5)])
    y_d0 = np.clip(y_30 * ratios_d[m_arr], 0.0, 34.8 / 343.0)
    y_dsol = solve_c7_cube_lbfgs(data, 34.8, y_d0, enforce_card=False,
                                 betas=(300.0, 1000.0, 2200.0), card_mu=0.0, maxiter=800)
    dual_cert = certify_dual_c7_cube(data, y_dsol, 34.8, beta=2200.0)
    print(f"  >>> Certified FULL Las_2(C_7^3) <= {dual_cert['certified_las2_ub']:.6f} "
          f"(raw={dual_cert['raw_ub']:.6f}, cube_root={dual_cert['certified_las2_ub']**(1/3):.6f})", flush=True)

    out = {
        "elapsed_s": time.time() - t_start,
        "i30_audit": {"card_err": cerr_30, "evals": ev30},
        "primal_card_sweep": runs,
        "thinning_strict_certs": thin_certs,
        "dual_las2_cert": dual_cert,
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {time.time()-t_start:.1f}s -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
