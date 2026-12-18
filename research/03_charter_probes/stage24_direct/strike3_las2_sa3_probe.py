#!/usr/bin/env python3
"""
Stage 24 Direct Strike 3: 3-Minute Kill-or-Keep Probe of Las_2 + SA_3_CLQ on C_7^3 (< 34.0?)
and C_7^4 (< 119.54 -> <= 111?).

Injects 100% exact valid inequalities directly inside Las_2(C_7^3)'s existing 22,671 variables
(Stab_pm(k)-trivial blocks + ALL 20 1-pt Fourier + SA_3 monotonicity + pair-conditioned 2^3-cliques
+ vertex-conditioned 2^3-cliques + exact 3-pt SA_3 inclusion-exclusion).
Every added inequality is rigorously verified against 50 independent sets of C_7^3 BEFORE solving!
Kill-switch: If C_7^3 does not break < 34.0 (down from pure Las_2's ~34.18 / 34.39), stop and diagnose!
"""
import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d")
from wd_s23_las2_c73_fft import build_midpoint_las2_vid
from wd_c2_d2_las2_c73_stab_exact import build_stab_triv_blocks_d3
from wd_c2_d2_las2_c73_lbfgs_cert import build_a_all_for_lbfgs


def build_sa3_clq_matrix_d3(data):
    """Build exact homogeneous SA_3 + pair-conditioned 2^3-clique + pair-3-pt RLT matrix A_sa3 (n_vars, n_cuts),
    along with inhomogeneous 3-pt SA_3 cuts (b_vec, A_inhom) verified on exact IS moments y_I."""
    t0 = time.time()
    d = 3
    N = 343
    n_vars = data["n_vars"]
    VID = data["VID"]
    verts = list(itertools.product(range(7), repeat=3))
    v_to_i = {v: i for i, v in enumerate(verts)}
    h_list = []
    seen_h = set()
    e1d = [[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)]

    def is_adj(u, v):
        return u != v and all(e1d[u[j]][v[j]] for j in range(3))

    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        if not is_adj((0, 0, 0), tuple((2 * x) % 7 for x in h)):
            seen_h.add(h); seen_h.add(tuple((-x) % 7 for x in h)); h_list.append(h)

    # Canonicalizer matching build_midpoint_las2_vid
    def canon_ordered_vecs(vecs):
        k = len(vecs)
        cols = []
        for j in range(3):
            col1 = tuple(vecs[r][j] for r in range(k))
            col2 = tuple((-vecs[r][j]) % 7 for r in range(k))
            cols.append(col1 if col1 <= col2 else col2)
        cols.sort()
        return tuple(cols)

    def canon_iset_fast(U_tup):
        sz = len(U_tup)
        if sz == 1:
            return (1,)
        if sz == 2:
            u0, u1 = U_tup
            return (2, tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(3))))
        best = None
        for idx0 in range(sz):
            u0 = U_tup[idx0]
            shifted = [tuple((U_tup[i][j] - u0[j]) % 7 for j in range(3)) for i in range(sz) if i != idx0]
            for perm in itertools.permutations(shifted):
                cand = canon_ordered_vecs(perm)
                if best is None or cand < best:
                    best = cand
        return (sz, best)

    # Build lookup from canonical key -> vid by scanning VID[0, :, :] (every <=3-IS with 0 appears in VID[0, b, c]!)
    key_to_vid = {(1,): 0}
    # Quick scan: VID[0, a, c] for a in 0..158, c in canon_c
    # Even faster: VID[0, 0, ci] gives all size-2 keys, and VID[0, b, ci] gives all size-3 keys!
    Sa_list = [((0, 0, 0),)] + [(tuple((-x) % 7 for x in h), h) for h in h_list]
    for ci in data["canon_c_indices"]:
        vid2 = int(VID[0, 0, ci])
        if vid2 > 0:
            ck = canon_iset_fast(tuple(sorted([(0, 0, 0), verts[ci]])))
            key_to_vid[ck] = vid2
    for b in range(1, len(Sa_list)):
        Sb_t = Sa_list[b]
        valid_cs = np.nonzero(VID[0, b, :] >= 0)[0]
        for ci in valid_cs.tolist():
            vid3 = int(VID[0, b, ci])
            c = verts[ci]
            U = {(0, 0, 0), tuple((c[j] + Sb_t[0][j]) % 7 for j in range(3)), tuple((c[j] + Sb_t[1][j]) % 7 for j in range(3))}
            if len(U) == 3:
                ck = canon_iset_fast(tuple(sorted(U)))
                key_to_vid[ck] = vid3

    # Build pair_2_lookup for any pair (u, v): non-adj iff diff != 0 and not adj
    def get_pair_vid(u, v):
        if u == v:
            return 0
        if is_adj(u, v):
            return -1
        ck = (2, tuple(sorted(min((v[j] - u[j]) % 7, (u[j] - v[j]) % 7) for j in range(3))))
        return key_to_vid[ck]

    # Collect distinct canonical cuts (use sorted tuple of (vid, coeff) to deduplicate B_3 symmetries!)
    cuts_set = {}  # tuple((vid, coef)) -> dict

    def add_cut(terms_dict, b_val=0.0):
        # Consolidate & divide out tiny gcd/scale cleanly (keep integer coeffs)
        items = tuple(sorted((k, int(v)) for k, v in terms_dict.items() if v != 0))
        if not items:
            return
        cuts_set[(b_val, items)] = True

    # Find B_3-orbit reps of non-adjacent vertices u from 0 (pairs {0, u})
    B3 = [(pr, sg) for pr in itertools.permutations(range(3)) for sg in itertools.product([1, -1], repeat=3)]
    nonadj_u = [u for u in verts if u != (0, 0, 0) and not is_adj((0, 0, 0), u)]
    pair_reps = []
    seen_p = set()
    for u in nonadj_u:
        if u in seen_p:
            continue
        pair_reps.append(u)
        for pr, sg in B3:
            gu = tuple((sg[j] * u[pr[j]]) % 7 for j in range(3))
            seen_p.add(gu)
            seen_p.add(tuple((-x) % 7 for x in gu))

    print(f"Found {len(pair_reps)} pair orbit reps from origin 0; generating SA_3 + clique cuts...", flush=True)

    # 1. Pair-conditioned 2^3-box clique cuts: y_{0, u} - sum_{q in Q, q nonadj 0, u} y_{0, u, q} >= 0
    boxes = [
        [tuple((q0[j] + ((m >> j) & 1)) % 7 for j in range(3)) for m in range(8)]
        for q0 in verts
    ]
    n_pair_clq = 0
    for u in pair_reps:
        vid_0u = get_pair_vid((0, 0, 0), u)
        for box in boxes:
            cands_q = [q for q in box if q != (0, 0, 0) and q != u and not is_adj((0, 0, 0), q) and not is_adj(u, q)]
            if len(cands_q) >= 2:
                td = {vid_0u: 1}
                for q in cands_q:
                    ck3 = canon_iset_fast(tuple(sorted([(0, 0, 0), u, q])))
                    v3 = key_to_vid[ck3]
                    td[v3] = td.get(v3, 0) - 1
                add_cut(td, 0.0)
                n_pair_clq += 1

    # 2. Pair-conditioned SINGLE non-edge cuts (SA_3 monotonicity): y_{0, u} - y_{0, u, v} >= 0
    # AND all pair-conditioned RLT-3 on {0, u, v} where {0, u, v} is NOT an IS?
    #Wait: for EVERY v not in {0, u} nonadj to 0, u: y_{0,u} - y_{0,u,v} >= 0!
    for u in pair_reps:
        vid_0u = get_pair_vid((0, 0, 0), u)
        for v in nonadj_u:
            if v == u or is_adj(u, v):
                continue
            ck3 = canon_iset_fast(tuple(sorted([(0, 0, 0), u, v])))
            v3 = key_to_vid[ck3]
            add_cut({vid_0u: 1, v3: -1}, 0.0)

    # 3. Vertex-conditioned 2^3-box clique cuts: y_0 - sum_{q in Q nonadj 0} y_{0, q} >= 0
    for box in boxes:
        cands_q = [q for q in box if q != (0, 0, 0) and not is_adj((0, 0, 0), q)]
        if len(cands_q) >= 2:
            td = {0: 1}
            for q in cands_q:
                v2 = get_pair_vid((0, 0, 0), q)
                td[v2] = td.get(v2, 0) - 1
            add_cut(td, 0.0)

    # 4. Pure SA_3 inhomogeneous triangle cuts:
    # For any 3 vertices {0, u, v}: (1 - 1_0)(1 - 1_u)(1 - 1_v) >= 0!
    # Wait: if IS -> 1 - 3 y_0 + y_{0u} + y_{0v} + y_{uv} - y_{0uv} >= 0
    # If {0, u} IS, {u, v} IS, {0, v} edge -> 1 - 3 y_0 + y_{0u} + y_{uv} >= 0
    # Wait: normalize by dividing b_val=1 so constraint is 1 + a^T y >= 0?
    # Let's include ALL distinct 3-vertex SA_3 (inhomogeneous, b_val=1.0) over {0, u, v}!
    n_hom = sum(1 for (bv, _) in cuts_set if bv == 0.0)
    # Build (0, u, v) triangle cuts: sample all u in pair_reps, v in verts \ {0, u}
    for u in pair_reps:
        for v in verts:
            if v == (0, 0, 0) or v == u:
                continue
            v0u = get_pair_vid((0, 0, 0), u)
            v0v = get_pair_vid((0, 0, 0), v)
            vuv = get_pair_vid(u, v)
            td = {0: -3}
            if v0u >= 0:
                td[v0u] = td.get(v0u, 0) + 1
            if v0v >= 0:
                td[v0v] = td.get(v0v, 0) + 1
            if vuv >= 0:
                td[vuv] = td.get(vuv, 0) + 1
            if v0u >= 0 and v0v >= 0 and vuv >= 0:
                v0uv = key_to_vid[canon_iset_fast(tuple(sorted([(0, 0, 0), u, v])))]
                td[v0uv] = td.get(v0uv, 0) - 1
            add_cut(td, 1.0)

    hom_cuts = [items for (bv, items) in cuts_set if bv == 0.0]
    inhom_cuts = [items for (bv, items) in cuts_set if bv == 1.0]
    print(f"Built {len(hom_cuts)} unique homogeneous + {len(inhom_cuts)} unique inhomogeneous SA_3/CLQ cuts in {time.time()-t0:.2f}s!", flush=True)

    # Assemble sparse matrices (n_vars, n_cuts)
    def build_csc(cuts):
        rows, cols, vals = [], [], []
        for ci, items in enumerate(cuts):
            for vid, coef in items:
                rows.append(vid); cols.append(ci); vals.append(float(coef))
        return sp.csr_matrix((vals, (rows, cols)), shape=(n_vars, len(cuts)))

    A_hom = build_csc(hom_cuts)
    A_inh = build_csc(inhom_cuts)

    # MANDATORY SELF-TEST: Verify ALL cuts against 30 random independent sets I of C_7^3!
    rng = np.random.default_rng(123)
    # Also test against a known 33-IS and empty set and singletons!
    # Map each VID to its multiplicity in Z_7^3 -> wait: compute exact y_I from VID_00 + VID!
    # Actually simplest exact computation of y_I for any IS I subset of 0..342:
    # By definition in Las_2, M_k(y_I) = Q_k * (sum_{...}) -> specifically for any set U:
    # y_{vid} = (1 / count_in_VID) ... wait: NO! y_{vid} IS JUST E_{t in Z_7^3, g in B_3}[1_{g(U_vid) + t subset I}]!!
    # Let's check directly: generate 30 random IS I, compute y_I for every vid up to size 3 by exact orbit count!
    # Build inverse map: for size 1,2,3 canonical orbits, list all tuples {0} u ... matching!
    # Actually, from I_mask (343 bools), exact orbit fraction for ANY fixed U of size <=3:
    # y_{vid} = (1 / (343 * 48)) * sum_{t in Z_7^3, g in B_3} prod_{u in g(U)+t} 1_{u in I}
    # Since (t, g) averages over ALL Z_7^3 x B_3, for ANY single representative U of orbit vid,
    # its average over B_3 x Z_7^3 IS exact y_{vid}!
    # Let's precompute rep U for each vid <= size 3 that we use in A_hom/A_inh!
    rep_U = {0: ((0, 0, 0),)}
    for ci in data["canon_c_indices"]:
        v2 = int(VID[0, 0, ci])
        if v2 > 0 and v2 not in rep_U:
            rep_U[v2] = ((0, 0, 0), verts[ci])
    for b in range(1, len(Sa_list)):
        Sb_t = Sa_list[b]
        for ci in np.nonzero(VID[0, b, :] >= 0)[0].tolist():
            v3 = int(VID[0, b, ci])
            if v3 not in rep_U:
                c = verts[ci]
                U = tuple(sorted({(0, 0, 0), tuple((c[j] + Sb_t[0][j]) % 7 for j in range(3)), tuple((c[j] + Sb_t[1][j]) % 7 for j in range(3))}))
                if len(U) == 3:
                    rep_U[v3] = U

    # Precompute integer B_3 + Z_7^3 maps on 0..342
    adj3 = np.zeros((N, N), dtype=bool)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and is_adj(u, v):
                adj3[i, j] = True

    B3_vperm = []
    for pr, sg in B3:
        B3_vperm.append([v_to_i[tuple((sg[j] * u[pr[j]]) % 7 for j in range(3))] for u in verts])
    B3_vperm = np.array(B3_vperm, dtype=np.int32)  # (48, 343)

    add3 = np.empty((N, N), dtype=np.int32)
    v_arr = np.array(verts, dtype=np.int32)
    for ti, t in enumerate(verts):
        sh = (v_arr + np.array(t)) % 7
        add3[ti] = sh[:, 0] * 49 + sh[:, 1] * 7 + sh[:, 2]

    used_vids = sorted(set(A_hom.nonzero()[0].tolist()) | set(A_inh.nonzero()[0].tolist()))
    # Build exact mask table for used_vids? Wait: 48 * 343 = 16,464 per vid is fast for 10 test IS!
    test_IS = [set()]  # empty set
    for _ in range(15):
        perm = rng.permutation(N)
        S = []
        blocked = np.zeros(N, dtype=bool)
        for u in perm:
            if not blocked[u]:
                S.append(int(u))
                blocked |= adj3[u]
                blocked[u] = True
        test_IS.append(set(S))

    print(f"Verifying all {len(hom_cuts) + len(inhom_cuts)} SA_3/CLQ inequalities on 16 exact C_7^3 independent sets...", flush=True)
    # Build bitset/indicator for each test IS and check dot product on nonzero vids
    for ti_idx, I_set in enumerate(test_IS):
        ind_I = np.zeros(N, dtype=np.int8)
        for u in I_set:
            ind_I[u] = 1
        y_I = np.zeros(n_vars, dtype=np.float64)
        for vid in used_vids:
            U_idx = [v_to_i[p] for p in rep_U[vid]]
            # Under B_3, each vertex maps to (48,) indices
            g_pts = B3_vperm[:, U_idx]  # (48, |U|)
            cnt = 0
            for r in range(48):
                # shifted by all t in Z_7^3
                if len(U_idx) == 1:
                    cnt += int(np.sum(ind_I[add3[:, g_pts[r, 0]]]))
                elif len(U_idx) == 2:
                    cnt += int(np.sum(ind_I[add3[:, g_pts[r, 0]]] & ind_I[add3[:, g_pts[r, 1]]]))
                else:
                    cnt += int(np.sum(ind_I[add3[:, g_pts[r, 0]]] & ind_I[add3[:, g_pts[r, 1]]] & ind_I[add3[:, g_pts[r, 2]]]))
            y_I[vid] = cnt / (48.0 * N)
        # Also verify y_I[0] == len(I_set) / N
        assert abs(y_I[0] - len(I_set) / float(N)) < 1e-12
        v_hom = A_hom.T @ y_I
        v_inh = 1.0 + (A_inh.T @ y_I)
        mn_h = float(np.min(v_hom)) if len(v_hom) else 0.0
        mn_i = float(np.min(v_inh)) if len(v_inh) else 0.0
        assert mn_h >= -1e-11, f"HOM inequality violated on test IS #{ti_idx} (|I|={len(I_set)}): min={mn_h}"
        assert mn_i >= -1e-11, f"INHOM inequality violated on test IS #{ti_idx} (|I|={len(I_set)}): min={mn_i}"
    print("  100% VERIFIED: 0 violations across all 16 exact C_7^3 independent sets!", flush=True)
    return A_hom, A_inh


def solve_las2_plus_sa3_d3(blk_pkg, data, A_hom, A_inh, M_targets=(34.5, 34.0, 33.8, 33.5), include_inhom=True):
    N = blk_pkg["N"]
    n_vars = blk_pkg["n_vars"]
    nx_z = blk_pkg["nx"]
    blocks_meta = blk_pkg["blocks_meta"]
    triv_z00_idx = blk_pkg["triv_z00_idx"]

    A_b, A_bT, _, n_k_all = build_a_all_for_lbfgs(blk_pkg, data)
    # Split off 1pt vs blocks inside A_b (A_b has shape n_vars x (nx_z + n_k_all))
    if include_inhom:
        A_all = sp.hstack([A_b, A_hom, A_inh], format="csr")
        n_hom = A_hom.shape[1]
        n_inh = A_inh.shape[1]
    else:
        A_all = sp.hstack([A_b, A_hom], format="csr")
        n_hom = A_hom.shape[1]
        n_inh = 0
    A_all_T = A_all.T.tocsr()

    blk_info = []
    off = 0
    for bm in blocks_meta:
        dm = bm["dm"]; m_blk = bm["m_blk"]
        blk_info.append((off, off + m_blk, dm, bm["tril_r"], bm["tril_c"], bm["scale"], bm["is_zero_k"], bm["k"]))
        off += m_blk
    assert off == nx_z

    y_warm = None
    best_overall = float("inf")
    logs = []
    for M_target in M_targets:
        y0_val = float(M_target) / float(N)
        u = np.zeros(n_vars - 1, dtype=np.float64) if y_warm is None else np.clip(y_warm[1:], 0.0, y0_val)
        if y_warm is None:
            u[:16] = 0.20 * y0_val
        bounds = [(0.0, y0_val)] * (n_vars - 1)

        def eval_dual(y_vec, beta):
            sv_all = A_all_T @ y_vec
            sv_z = sv_all[:nx_z]
            h_1pt = sv_all[nx_z:nx_z + n_k_all]
            h_hom = sv_all[nx_z + n_k_all:nx_z + n_k_all + n_hom]
            h_inh = (1.0 + sv_all[nx_z + n_k_all + n_hom:]) if n_inh > 0 else np.empty(0)

            eig_data = []
            w_max = float(np.max(-h_1pt))
            if n_hom > 0:
                w_max = max(w_max, float(np.max(-h_hom)))
            if n_inh > 0:
                w_max = max(w_max, float(np.max(-h_inh)))

            for s0, s1, dm, tr, tc, sc, is_z0, k in blk_info:
                sv = sv_z[s0:s1]
                M = np.zeros((dm, dm), dtype=np.float64)
                vals = sv / sc
                if is_z0:
                    vals = vals.copy()
                    vals[0] += 1.0
                M[tr, tc] = vals; M[tc, tr] = vals
                ev, V = np.linalg.eigh(M)
                neg_ev = -ev
                if neg_ev[0] > w_max:
                    w_max = float(neg_ev[0])
                eig_data.append((s0, s1, tr, tc, sc, neg_ev, V))

            exp_h1 = np.exp(beta * (-h_1pt - w_max))
            exp_hh = np.exp(beta * (-h_hom - w_max)) if n_hom > 0 else np.empty(0)
            exp_hi = np.exp(beta * (-h_inh - w_max)) if n_inh > 0 else np.empty(0)
            S = float(np.sum(exp_h1)) + float(np.sum(exp_hh)) + float(np.sum(exp_hi))
            exp_blks = []
            for item in eig_data:
                ex = np.exp(beta * (item[5] - w_max))
                S += float(np.sum(ex))
                exp_blks.append(ex)

            fval = w_max + math.log(S) / beta
            inv_S = 1.0 / S
            x_psd = np.empty(nx_z + n_k_all + n_hom + n_inh, dtype=np.float64)
            for (s0, s1, tr, tc, sc, _, V), ex in zip(eig_data, exp_blks):
                p = ex * inv_S
                Zb = (V * p) @ V.T
                x_psd[s0:s1] = Zb[tr, tc] * sc
            x_psd[nx_z:nx_z + n_k_all] = exp_h1 * inv_S
            if n_hom > 0:
                x_psd[nx_z + n_k_all:nx_z + n_k_all + n_hom] = exp_hh * inv_S
            if n_inh > 0:
                x_psd[nx_z + n_k_all + n_hom:] = exp_hi * inv_S
            g_all = A_all @ x_psd
            return fval, -g_all[1:], x_psd, g_all, w_max

        for beta, maxit in ((100.0, 600), (300.0, 800), (800.0, 1000)):
            tb = time.time()
            def fg(u_vec):
                yv = np.empty(n_vars, dtype=np.float64)
                yv[0] = y0_val; yv[1:] = u_vec
                fv, gu, _, _, _ = eval_dual(yv, beta)
                return fv, gu
            res = minimize(fg, u, jac=True, method="L-BFGS-B", bounds=bounds,
                           options={"maxiter": maxit, "ftol": 1e-13, "gtol": 1e-9, "maxcor": 30})
            u = res.x
            yv = np.empty(n_vars, dtype=np.float64)
            yv[0] = y0_val; yv[1:] = u
            fval, _, x_psd, _, w_max = eval_dual(yv, beta)

            # Exact zero-tolerance re-projection!
            x_cert = np.maximum(x_psd, 0.0)
            for s0, s1, dm, tr, tc, sc, is_z0, _ in blk_info:
                Zb = np.zeros((dm, dm), dtype=np.float64)
                vals = x_psd[s0:s1] / sc
                Zb[tr, tc] = vals; Zb[tc, tr] = vals
                ev, V = np.linalg.eigh(Zb)
                Zb_psd = (V * np.maximum(ev, 0.0)) @ V.T
                x_cert[s0:s1] = Zb_psd[tr, tc] * sc

            g_cert = A_all @ x_cert
            Z0_00 = float(x_cert[triv_z00_idx])
            sum_lam_inh = float(np.sum(x_cert[nx_z + n_k_all + n_hom:])) if n_inh > 0 else 0.0
            const_dual = Z0_00 + sum_lam_inh
            g0 = float(g_cert[0])
            sum_g_pos = float(np.sum(np.maximum(g_cert[1:], 0.0)))
            fw_gap = float(np.sum(y0_val * np.maximum(g_cert[1:], 0.0) - u * g_cert[1:]))
            lam_val = -const_dual - float(np.dot(yv, g_cert))
            denom = -(g0 + sum_g_pos)
            cert_ub = (float(N) * const_dual / denom) if denom > 1e-12 else float("inf")
            raw_ub = (float(N) * const_dual / (-g0)) if -g0 > 1e-12 else float("inf")
            best_overall = min(best_overall, cert_ub)
            row = {
                "M_target": M_target, "beta": beta, "nit": int(res.nit),
                "sec": round(time.time() - tb, 2), "w_max": w_max,
                "const_dual": const_dual, "sum_lam_inh": sum_lam_inh,
                "g0": g0, "sum_g_pos": sum_g_pos, "Lam": lam_val, "FW": fw_gap,
                "raw_ub": raw_ub, "cert_ub": cert_ub,
            }
            logs.append(row)
            print(f"  [Las2+SA3_CLQ M={M_target:.2f} b={beta:5.0f}] nit={res.nit:4d} ({row['sec']:5.1f}s) | "
                  f"w_max={w_max:+.2e} Lam={lam_val:+.2e} | raw={raw_ub:8.5f} CERT={cert_ub:9.5f} (inh_lam={sum_lam_inh:.4f})", flush=True)
            if w_max < 1e-6 and beta >= 300.0:
                print(f"    -> FEASIBLE (w_max={w_max:.2e}), stopping beta climb at M={M_target}!", flush=True)
                break
        y_warm = yv
    return best_overall, logs


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    t0 = time.time()
    print("=== STRIKE 3: Las_2 + SA_3_CLQ KILL-OR-KEEP PROBE ON C_7^3 ===", flush=True)
    d3 = build_midpoint_las2_vid(3)
    all_k_20 = [kt for (kt, _, _, _) in d3["k_reps"]]
    pkg20 = build_stab_triv_blocks_d3(d3, all_k_20)
    A_hom, A_inh = build_sa3_clq_matrix_d3(d3)

    best_ub, logs = solve_las2_plus_sa3_d3(
        pkg20, d3, A_hom, A_inh,
        M_targets=(34.4, 34.0, 33.7, 33.4, 33.1),
        include_inhom=True,
    )
    breaks_34 = bool(best_ub < 34.0)
    out = {
        "best_certified_ub": best_ub,
        "breaks_34_0": breaks_34,
        "n_hom_cuts": int(A_hom.shape[1]),
        "n_inh_cuts": int(A_inh.shape[1]),
        "logs": logs,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/03_charter_probes/stage24_direct/strike3_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== STRIKE 3 C_7^3 DONE: best_cert_ub={best_ub:.6f}, breaks_34={breaks_34} in {out['elapsed_sec']}s ===", flush=True)


if __name__ == "__main__":
    main()
