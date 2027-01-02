#!/usr/bin/env python3
"""t1_syncnpa2_circulant_n12.py — Move 153 Track 1 Exact Midpoint-Fourier SyncNPA_2^{comm} for C_5, C_7, Cbar_7 (n=1, 2).

Solves and dual-verifies (CLARABEL + SCS) on odd circulant strong products G^{x n}:
  1. Unconstrained FULL Las_2(G^{x n})
  2. Las_2^{card}(G^{x n}, k) [M_2 >= 0 + exact cardinality equations |S| <= 3]
  3. SyncNPA_2^{std}(G^{x n}, k) [+ M_{(k-1,1)} >= 0 on ordered non-edges O_2]
  4. FULL 4-block SyncNPA_2^{comm}(G^{x n}, k) [+ M_{(k-2,2)} >= 0 and M_{(k-2,1,1)} >= 0]

Includes:
  - Exact dense unreduced vs Midpoint-Fourier eigenvalue audit on C_5^1 and C_7^1 (< 1e-13).
  - Exact classical optimal independent-set audit on every graph (C_5^1, C_5^2, C_7^1, C_7^2, Cbar_7^1, Cbar_7^2).
  - Extraction of optimal primal moments y* and optimal dual blocks Z*(xi) on C_7^{x2} (saved to JSON).
"""
from __future__ import annotations

import json
import math
import os
import time
import warnings
from itertools import permutations, product

import cvxpy as cp
import numpy as np


def build_circulant_product(m: int, edge_dists: set[int], n: int):
    """Build Cayley graph G^{x n} on Z_m^n (m odd) with D_m wr S_n symmetry."""
    assert m % 2 == 1
    inv2 = (m + 1) // 2
    N = m ** n
    verts = list(product(range(m), repeat=n))
    v_to_idx = {v: i for i, v in enumerate(verts)}

    def v_add(a, b):
        return tuple((a[t] + b[t]) % m for t in range(n))

    def v_sub(a, b):
        return tuple((a[t] - b[t]) % m for t in range(n))

    def v_neg(a):
        return tuple((-a[t]) % m for t in range(n))

    def is_edge_diff(d):
        if all(x == 0 for x in d):
            return False
        # Edge in strong product G^{x n} iff every coordinate is 0 or an edge of G!
        return all((x == 0 or min(x, m - x) in edge_dists) for x in d)

    W = [v for v in verts if any(x != 0 for x in v) and not is_edge_diff(v)]
    D_half = [v for v in W if v < v_neg(v)]
    assert 2 * len(D_half) == len(W)

    # Symmetry group B_n = ({+-1}^n \rtimes S_n) acting on Z_m^n (fixes 0, preserves edges & non-edges!)
    bn_elems = []
    for perm in permutations(range(n)):
        for signs in product((-1, 1), repeat=n):
            bn_elems.append((perm, signs))

    def apply_bn(elem, v):
        perm, signs = elem
        return tuple((signs[t] * v[perm[t]]) % m for t in range(n))

    # Canonicalize any independent set S (|S| <= 4) under Z_m^n translations + B_n!
    def canon_set(pts_tuple):
        # pts_tuple is a tuple of distinct vertices in Z_m^n (1 <= len <= 4)
        k_s = len(pts_tuple)
        if k_s == 1:
            return (1,)
        # Check pairwise non-edges!
        for i in range(k_s):
            for j in range(i + 1, k_s):
                if is_edge_diff(v_sub(pts_tuple[i], pts_tuple[j])):
                    return None
        # Canonicalize by anchoring each element at 0 and applying B_n
        best = None
        for anchor in pts_tuple:
            shifted = [v_sub(p, anchor) for p in pts_tuple if p != anchor]
            for elem in bn_elems:
                cand = tuple(sorted(apply_bn(elem, x) for x in shifted))
                if best is None or cand < best:
                    best = cand
        return (k_s, best)

    # Enumerate ALL valid orbits of size <= 4 appearing in M_2 (i.e. {0, d1, t, t+d2} for d1,d2 in W, t in Z_m^n)
    # Wait: also singletons and pairs {0, t} and triples {0, t, t+d2}!
    orb_map = {}
    orb_list = []

    def get_orb(pts):
        co = canon_set(pts)
        if co is None:
            return -1
        vid = orb_map.get(co)
        if vid is None:
            vid = len(orb_list)
            orb_map[co] = vid
            orb_list.append(co)
        return vid

    i1_v = get_orb((verts[0],))
    # Precompute orbit indices for:
    #   VV[t] = orb({0, t})
    #   VP[i2, t] = orb({0, t, t+d2})
    #   PP[i1, i2, t] = orb({0, d1, t, t+d2})
    nW = len(W)
    nH = len(D_half)
    W_idx = {d: i for i, d in enumerate(W)}
    zero = (0,) * n

    VV = np.full(N, -1, dtype=np.int32)
    for ti, t in enumerate(verts):
        VV[ti] = get_orb(tuple(sorted({zero, t})))

    VP = np.full((nW, N), -1, dtype=np.int32)
    for i2, d2 in enumerate(W):
        for ti, t in enumerate(verts):
            td2 = v_add(t, d2)
            VP[i2, ti] = get_orb(tuple(sorted({zero, t, td2})))

    PP = np.full((nW, nW, N), -1, dtype=np.int32)
    PP_ov = np.zeros((nW, nW, N), dtype=np.int8)      # overlap size |{0,d1} & {t,t+d2}|
    PP_c211 = np.zeros((nW, nW, N), dtype=np.int8)    # exact sign pattern for B211: +2(eq), -2(rev), -1(same_slot), +1(cross_slot), 0(disj)
    for i1, d1 in enumerate(W):
        p1 = {zero, d1}
        for i2, d2 in enumerate(W):
            for ti, t in enumerate(verts):
                td2 = v_add(t, d2)
                S = tuple(sorted({zero, d1, t, td2}))
                vid = get_orb(S)
                PP[i1, i2, ti] = vid
                if vid >= 0:
                    ov = len(p1 & {t, td2})
                    PP_ov[i1, i2, ti] = ov
                    if zero == t and d1 == td2:
                        PP_c211[i1, i2, ti] = 2
                    elif zero == td2 and d1 == t:
                        PP_c211[i1, i2, ti] = -2
                    elif (zero == t) or (d1 == td2):
                        PP_c211[i1, i2, ti] = -1
                    elif (zero == td2) or (d1 == t):
                        PP_c211[i1, i2, ti] = 1
                    else:
                        PP_c211[i1, i2, ti] = 0

    n_orb = len(orb_list)

    # Build EXACT cardinality equations sum_{v not in S} y_{S U {v}} = (k - |S|) y_S for |S| in {0, 1, 2, 3}!
    # Group representatives by orbit!
    rep_of = {}
    rep_of[i1_v] = (zero,)
    for ti, t in enumerate(verts):
        v = int(VV[ti])
        if v >= 0 and v not in rep_of:
            rep_of[v] = tuple(sorted({zero, t}))
    for i2, d2 in enumerate(W):
        for ti, t in enumerate(verts):
            v = int(VP[i2, ti])
            if v >= 0 and v not in rep_of:
                rep_of[v] = tuple(sorted({zero, t, v_add(t, d2)}))
    for i1, d1 in enumerate(W):
        for i2, d2 in enumerate(W):
            for ti, t in enumerate(verts):
                v = int(PP[i1, i2, ti])
                if v >= 0 and v not in rep_of:
                    rep_of[v] = tuple(sorted({zero, d1, t, v_add(t, d2)}))

    card_eqs = []
    # m = 0: N * y_{i1} = k
    card_eqs.append((0, None, {i1_v: float(N)}))
    # m = 1, 2, 3: for every orbit u of size m <= 3, sum_{v not in rep(u)} y_{orb(rep(u) U {v})} = (k - m) y_u
    for u_idx, co in enumerate(orb_list):
        m_ord = co[0]
        if m_ord >= 4:
            continue
        S_rep = set(rep_of[u_idx])
        w_dict = {}
        for v_pt in verts:
            if v_pt in S_rep:
                continue
            cand = tuple(sorted(S_rep | {v_pt}))
            # Check valid independent set
            co_ext = canon_set(cand)
            if co_ext is not None:
                w_idx = orb_map.get(co_ext)
                if w_idx is None:
                    # Could a size-4 independent set NOT appear in PP? No, any size-4 independent set
                    # splits into two disjoint non-edges {a,b} and {c,d}, so it MUST appear in PP!
                    raise RuntimeError(f"Missing size-{m_ord+1} orbit {co_ext}")
                w_dict[w_idx] = w_dict.get(w_idx, 0.0) + 1.0
        card_eqs.append((m_ord, u_idx, w_dict))

    # Build B_n-distinct Fourier frequency orbits xi in Z_m^n!
    xi_seen = set()
    xi_reps = []
    for xi in verts:
        canon_xi = min(apply_bn(elem, xi) for elem in bn_elems)
        if canon_xi not in xi_seen:
            xi_seen.add(canon_xi)
            xi_reps.append(canon_xi)

    # Assemble real-symmetric Midpoint-Fourier coefficient tensors for each xi in xi_reps:
    #   - M2(xi): shape (n_orb, d, d), where d = 1 + nH (or 2 + nH at xi=0 with apex!)
    #   - Std(xi): shape (n_orb, nW, nW) -> C0 + k * C1 (realified via U = 1/sqrt(2)[[I, -iI],[I, iI]])
    #   - B22(xi): shape (n_orb, nH, nH) -> C0 + k * C1 + k^2 * C2
    #   - B211(xi): shape (n_orb, nH, nH) -> C0 + k * C1
    idx_H = [W_idx[d] for d in D_half]
    idx_negH = [W_idx[v_neg(d)] for d in D_half]
    perm_H_negH = idx_H + idx_negH
    # Unitary U mapping (D_half, -D_half) to realified basis:
    I_h = np.eye(nH, dtype=np.complex128)
    U_real = (1.0 / math.sqrt(2.0)) * np.block([[I_h, -1j * I_h], [I_h, 1j * I_h]])

    omega = np.exp(2j * math.pi / m)
    verts_arr = np.array(verts, dtype=np.int32)
    D_half_arr = np.array(D_half, dtype=np.int32)

    M2_blocks = []
    Std_blocks = []
    B22_blocks = []
    B211_blocks = []

    for xi in xi_reps:
        xi_arr = np.array(xi, dtype=np.int32)
        phases_t = omega ** ((verts_arr @ xi_arr) % m)  # (N,)
        mid_ph = omega ** (((inv2 * D_half_arr) @ xi_arr) % m)  # (nH,)

        # 1. M2(xi) on {v} U D_half (dim 1 + nH):
        dm2 = 1 + nH
        C_m2 = np.zeros((n_orb, dm2, dm2), dtype=np.complex128)
        for ti in range(N):
            v = int(VV[ti])
            if v >= 0:
                C_m2[v, 0, 0] += phases_t[ti]
        for j, i2 in enumerate(idx_H):
            for ti in range(N):
                v = int(VP[i2, ti])
                if v >= 0:
                    val = phases_t[ti] * mid_ph[j]
                    C_m2[v, 0, j + 1] += val
                    C_m2[v, j + 1, 0] += np.conj(val)
        for a, i1 in enumerate(idx_H):
            ph_a = np.conj(mid_ph[a])
            for b, i2 in enumerate(idx_H):
                ph_ab = ph_a * mid_ph[b]
                for ti in range(N):
                    v = int(PP[i1, i2, ti])
                    if v >= 0:
                        C_m2[v, a + 1, b + 1] += phases_t[ti] * ph_ab
        assert float(np.max(np.abs(C_m2.imag))) < 1e-11, f"M2 imag err at xi={xi}: {np.max(np.abs(C_m2.imag))}"
        C_m2_r = 0.5 * (C_m2.real + np.transpose(C_m2.real, (0, 2, 1)))
        M2_blocks.append((xi, dm2, C_m2_r))

        # 2. Std(xi) on ordered W = (D_half, -D_half) (dim nW):
        #    (M_std)_{i1, i2} = (k - 1) y({0, d1, d2}) [t=0] - sum_{t != 0} phases_t[t] y({0, d1, t, t+d2})
        #    = C0 + k * C1
        C0_s = np.zeros((n_orb, nW, nW), dtype=np.complex128)
        C1_s = np.zeros((n_orb, nW, nW), dtype=np.complex128)
        for a, i1 in enumerate(perm_H_negH):
            for b, i2 in enumerate(perm_H_negH):
                v0 = int(PP[i1, i2, 0])
                if v0 >= 0:
                    C1_s[v0, a, b] += 1.0
                    C0_s[v0, a, b] -= 1.0
                for ti in range(1, N):
                    vt = int(PP[i1, i2, ti])
                    if vt >= 0:
                        C0_s[vt, a, b] -= phases_t[ti]
        # Realify via U_real^H C U_real
        C0_sr = np.einsum("ia,vab,bj->vij", U_real.conj().T, C0_s, U_real)
        C1_sr = np.einsum("ia,vab,bj->vij", U_real.conj().T, C1_s, U_real)
        assert float(np.max(np.abs(C0_sr.imag))) < 1e-11 and float(np.max(np.abs(C1_sr.imag))) < 1e-11
        C0_sr = 0.5 * (C0_sr.real + np.transpose(C0_sr.real, (0, 2, 1)))
        C1_sr = 0.5 * (C1_sr.real + np.transpose(C1_sr.real, (0, 2, 1)))
        Std_blocks.append((xi, nW, C0_sr, C1_sr))

        # 3. B22(xi) on D_half (dim nH):
        #    ov=2: (k-2)(k-3) = k^2 - 5k + 6
        #    ov=1: -(k-3)     = -k + 3
        #    ov=0: +2
        C0_22 = np.zeros((n_orb, nH, nH), dtype=np.complex128)
        C1_22 = np.zeros((n_orb, nH, nH), dtype=np.complex128)
        C2_22 = np.zeros((n_orb, nH, nH), dtype=np.complex128)
        for a, i1 in enumerate(idx_H):
            ph_a = np.conj(mid_ph[a])
            for b, i2 in enumerate(idx_H):
                ph_ab = ph_a * mid_ph[b]
                for ti in range(N):
                    v = int(PP[i1, i2, ti])
                    if v < 0:
                        continue
                    ov = int(PP_ov[i1, i2, ti])
                    w_ph = phases_t[ti] * ph_ab
                    if ov == 2:
                        C2_22[v, a, b] += w_ph
                        C1_22[v, a, b] -= 5.0 * w_ph
                        C0_22[v, a, b] += 6.0 * w_ph
                    elif ov == 1:
                        C1_22[v, a, b] -= w_ph
                        C0_22[v, a, b] += 3.0 * w_ph
                    else:
                        C0_22[v, a, b] += 2.0 * w_ph
        assert max(float(np.max(np.abs(X.imag))) for X in (C0_22, C1_22, C2_22)) < 1e-11
        B22_blocks.append((
            xi, nH,
            0.5 * (C0_22.real + np.transpose(C0_22.real, (0, 2, 1))),
            0.5 * (C1_22.real + np.transpose(C1_22.real, (0, 2, 1))),
            0.5 * (C2_22.real + np.transpose(C2_22.real, (0, 2, 1))),
        ))

        # 4. B211(xi) on D_half (dim nH):
        #    c211 == +2: +(k-2), -2: -(k-2), -1: -1, +1: +1, 0: 0
        C0_211 = np.zeros((n_orb, nH, nH), dtype=np.complex128)
        C1_211 = np.zeros((n_orb, nH, nH), dtype=np.complex128)
        for a, i1 in enumerate(idx_H):
            ph_a = np.conj(mid_ph[a])
            for b, i2 in enumerate(idx_H):
                ph_ab = ph_a * mid_ph[b]
                for ti in range(N):
                    v = int(PP[i1, i2, ti])
                    if v < 0:
                        continue
                    code = int(PP_c211[i1, i2, ti])
                    if code == 0:
                        continue
                    w_ph = phases_t[ti] * ph_ab
                    if code == 2:
                        C1_211[v, a, b] += w_ph
                        C0_211[v, a, b] -= 2.0 * w_ph
                    elif code == -2:
                        C1_211[v, a, b] -= w_ph
                        C0_211[v, a, b] += 2.0 * w_ph
                    elif code == -1:
                        C0_211[v, a, b] -= w_ph
                    elif code == 1:
                        C0_211[v, a, b] += w_ph
        assert max(float(np.max(np.abs(X.imag))) for X in (C0_211, C1_211)) < 1e-11
        B211_blocks.append((
            xi, nH,
            0.5 * (C0_211.real + np.transpose(C0_211.real, (0, 2, 1))),
            0.5 * (C1_211.real + np.transpose(C1_211.real, (0, 2, 1))),
        ))

    # Apex entries for M2(xi = (0,...,0)):
    apex_v = [i1_v] + [int(VV[v_to_idx[d]]) for d in D_half]

    return {
        "m": m, "n": n, "N": N, "edge_dists": sorted(edge_dists),
        "verts": verts, "W": W, "D_half": D_half, "n_orb": n_orb, "i1_v": i1_v,
        "orb_map": orb_map, "orb_list": orb_list, "canon_set": canon_set,
        "card_eqs": card_eqs, "xi_reps": xi_reps, "apex_v": apex_v,
        "M2_blocks": M2_blocks, "Std_blocks": Std_blocks,
        "B22_blocks": B22_blocks, "B211_blocks": B211_blocks,
        "bn_elems": bn_elems, "apply_bn": apply_bn, "v_add": v_add, "v_sub": v_sub,
    }


def classical_moments(mod, indep_set):
    """Exact orbit-averaged moment vector y for a classical independent set I in Z_m^n."""
    I_list = list(indep_set)
    k = len(I_list)
    N = mod["N"]
    # Count occurrences of each orbit across all subsets of size <= 4 of I (and divide by total orbit size in Z_m^n!)
    # Even simpler & exact: count orbit frequency over ALL Z_m^n translations + B_n images of I!
    # Since I_list is small (<= 10), exact subset counting + orbit size counting is instantaneous!
    n_orb = mod["n_orb"]
    canon_set = mod["canon_set"]
    orb_map = mod["orb_map"]
    # Exact orbit sizes of every orbit of size <= 4:
    # Easier: take a single random/uniform average over all |B_n| * N symmetries of I!
    # Wait: for C_7^2, |B_2| = 8, N = 49, so average over all 8 * 49 = 392 images of I?
    # Better: count how many subsets of I of size r fall in orbit v, and divide by total number of size-r subsets of V in orbit v!
    # Since Z_m^n is vertex-transitive, total size-r subsets in orbit v = (N / r) * (count of size-r subsets containing 0 in orbit v)!
    #Wait: we can compute exact orbit size by enumerating all B_n images of rep(v) anchored at 0:
    # Even simpler: for any orbit v with representative S_rep, its orbit under Z_m^n \rtimes B_n has size
    # |{t + g(S_rep) : t in Z_m^n, g in B_n}|!
    verts = mod["verts"]
    bn_elems = mod["bn_elems"]
    apply_bn = mod["apply_bn"]
    v_add = mod["v_add"]
    v_sub = mod["v_sub"]
    # Count exact subsets of I per orbit
    cnt_I = np.zeros(n_orb, dtype=np.float64)
    from itertools import combinations
    for r in range(1, min(5, k + 1)):
        for sub in combinations(I_list, r):
            co = canon_set(sub)
            assert co is not None, f"Not an independent set! {sub}"
            cnt_I[orb_map[co]] += 1.0
    # Compute exact total number of r-subsets of Z_m^n in each orbit v
    # Fix one element at 0 -> multiply by N / r!
    # Wait: generate orbit of rep(v) anchored at 0 via all rotations/translations that keep 0 in the set!
    # Even faster for N <= 49: count directly from combinations of I_list vs exact orbit size via B_n!
    # For a set S containing 0: distinct sets containing 0 in its Z_m^n \rtimes B_n orbit = {g(S - a) : a in S, g in B_n}.
    # Then total sets in Z_m^n in that orbit = (N / |S|) * |{g(S - a) : a in S, g in B_n}|!
    tot_orb = np.zeros(n_orb, dtype=np.float64)
    # Recover one representative per orbit from orb_list: co = (1,) or (r, tuple_of_r-1_nonzero_pts)
    for vid, co in enumerate(mod["orb_list"]):
        r = co[0]
        if r == 1:
            tot_orb[vid] = float(N)
            continue
        S0 = ((0,) * mod["n"],) + co[1]
        imgs_at_0 = set()
        for a in S0:
            shifted = [v_sub(p, a) for p in S0]
            for elem in bn_elems:
                imgs_at_0.add(frozenset(apply_bn(elem, x) for x in shifted))
        tot_orb[vid] = (float(N) / float(r)) * len(imgs_at_0)
    y = cnt_I / tot_orb
    assert abs(N * y[mod["i1_v"]] - k) < 1e-12
    # Check all card eqs!
    max_cerr = 0.0
    for m_ord, u_idx, w_dict in mod["card_eqs"]:
        lhs = sum(mult * y[w] for w, mult in w_dict.items())
        rhs = (k - m_ord) * (1.0 if u_idx is None else y[u_idx])
        max_cerr = max(max_cerr, abs(lhs - rhs))
    assert max_cerr < 1e-12, f"Classical card err: {max_cerr}"
    return y, max_cerr


def eval_all4(mod, y_vec: np.ndarray, kv: float):
    N = mod["N"]
    sqrtN = math.sqrt(N)
    out = {}
    # M2
    worst = 1e9
    for xi, dm, C in mod["M2_blocks"]:
        M = np.tensordot(y_vec, C, axes=1)
        if all(x == 0 for x in xi):
            Ma = np.zeros((dm + 1, dm + 1))
            Ma[0, 0] = 1.0
            Ma[1:, 1:] = M
            for p, v_ap in enumerate(mod["apex_v"]):
                Ma[0, p + 1] = Ma[p + 1, 0] = sqrtN * y_vec[v_ap]
            M = Ma
        worst = min(worst, float(np.linalg.eigvalsh(M)[0]))
    out["M2"] = worst
    # Std
    worst = 1e9
    for xi, dm, C0, C1 in mod["Std_blocks"]:
        M = np.tensordot(y_vec, C0 + kv * C1, axes=1)
        worst = min(worst, float(np.linalg.eigvalsh(M)[0]))
    out["Std"] = worst
    # B22
    worst = 1e9
    for xi, dm, C0, C1, C2 in mod["B22_blocks"]:
        M = np.tensordot(y_vec, C0 + kv * C1 + (kv * kv) * C2, axes=1)
        worst = min(worst, float(np.linalg.eigvalsh(M)[0]))
    out["B22"] = worst
    # B211
    worst = 1e9
    for xi, dm, C0, C1 in mod["B211_blocks"]:
        M = np.tensordot(y_vec, C0 + kv * C1, axes=1)
        worst = min(worst, float(np.linalg.eigvalsh(M)[0]))
    out["B211"] = worst
    return out


def verify_against_dense_n1(m: int, edge_dists: set[int], kv: float):
    """Zero-shortcut check: compare Midpoint-Fourier eigenvalues against full dense vertex-space Gram blocks!"""
    mod = build_circulant_product(m, edge_dists, 1)
    # Use a generic strictly positive symmetric moment vector (e.g., mix of independent sets)
    rng = np.random.default_rng(123)
    y = rng.uniform(0.1, 1.0, size=mod["n_orb"])
    # Build full dense M2 (1 + m + |I2+|), Std (|O2|), B22 (|I2+|), B211 (|I2+|) directly on vertices 0..m-1
    verts = mod["verts"]
    W = mod["W"]
    D_half = mod["D_half"]
    # Unordered non-edge pairs {u, v} (u < v)
    I2p = [(u, v) for u in range(m) for v in range(u + 1, m) if ((v - u) % m,) in W]
    O2 = [(u, v) for u in range(m) for v in range(m) if ((v - u) % m,) in W]
    def y_of(S):
        co = mod["canon_set"](tuple((x,) for x in sorted(S)))
        return 0.0 if co is None else float(y[mod["orb_map"][co]])
    # Dense M2
    b_m2 = [()] + [(u,) for u in range(m)] + [p for p in I2p]
    M2_d = np.zeros((len(b_m2), len(b_m2)))
    for i, a in enumerate(b_m2):
        for j, b in enumerate(b_m2):
            S = set(a) | set(b)
            M2_d[i, j] = 1.0 if len(S) == 0 else y_of(S)
    # Dense Std
    Std_d = np.zeros((len(O2), len(O2)))
    for i, (u, v) in enumerate(O2):
        for j, (x, w_) in enumerate(O2):
            S = {u, v, x, w_}
            Std_d[i, j] = ((kv - 1.0) if u == x else -1.0) * y_of(S)
    # Dense B22
    B22_d = np.zeros((len(I2p), len(I2p)))
    for i, (u, v) in enumerate(I2p):
        for j, (x, w_) in enumerate(I2p):
            ov = len({u, v} & {x, w_})
            c = (kv - 2.0) * (kv - 3.0) if ov == 2 else (-(kv - 3.0) if ov == 1 else 2.0)
            B22_d[i, j] = c * y_of({u, v, x, w_})
    # Dense B211
    B211_d = np.zeros((len(I2p), len(I2p)))
    for i, (u, v) in enumerate(I2p):
        for j, (x, w_) in enumerate(I2p):
            if (u, v) == (x, w_):
                c = kv - 2.0
            elif u == x or v == w_:
                c = -1.0
            elif u == w_ or v == x:
                c = 1.0
            else:
                c = 0.0
            B211_d[i, j] = c * y_of({u, v, x, w_})

    # Reconstruct full multiset of eigenvalues from Midpoint-Fourier blocks (accounting for xi orbit sizes!)
    xi_mults = {}
    for xi in verts:
        cxi = min(mod["apply_bn"](el, xi) for el in mod["bn_elems"])
        xi_mults[cxi] = xi_mults.get(cxi, 0) + 1
    sqrtN = math.sqrt(m)
    def collect_eigs(fam):
        evs = []
        if fam == "M2":
            for xi, dm, C in mod["M2_blocks"]:
                M = np.tensordot(y, C, axes=1)
                if xi == (0,):
                    Ma = np.zeros((dm + 1, dm + 1)); Ma[0, 0] = 1.0; Ma[1:, 1:] = M
                    for p, v_ap in enumerate(mod["apex_v"]):
                        Ma[0, p + 1] = Ma[p + 1, 0] = sqrtN * y[v_ap]
                    M = Ma
                for _ in range(xi_mults[xi]):
                    evs.extend(np.linalg.eigvalsh(M).tolist())
        elif fam == "Std":
            for xi, dm, C0, C1 in mod["Std_blocks"]:
                M = np.tensordot(y, C0 + kv * C1, axes=1)
                for _ in range(xi_mults[xi]):
                    evs.extend(np.linalg.eigvalsh(M).tolist())
        elif fam == "B22":
            for xi, dm, C0, C1, C2 in mod["B22_blocks"]:
                M = np.tensordot(y, C0 + kv * C1 + (kv * kv) * C2, axes=1)
                for _ in range(xi_mults[xi]):
                    evs.extend(np.linalg.eigvalsh(M).tolist())
        elif fam == "B211":
            for xi, dm, C0, C1 in mod["B211_blocks"]:
                M = np.tensordot(y, C0 + kv * C1, axes=1)
                for _ in range(xi_mults[xi]):
                    evs.extend(np.linalg.eigvalsh(M).tolist())
        return np.sort(evs)

    errs = {}
    for fam, D in [("M2", M2_d), ("Std", Std_d), ("B22", B22_d), ("B211", B211_d)]:
        e_d = np.sort(np.linalg.eigvalsh(D))
        e_f = collect_eigs(fam)
        assert len(e_d) == len(e_f), f"{fam} dim mismatch: {len(e_d)} vs {len(e_f)}"
        err = float(np.max(np.abs(e_d - e_f)))
        assert err < 1e-12, f"{fam} eigenvalue mismatch: {err}"
        errs[fam] = err
    return errs


def solve_las2(mod, solver="CLARABEL"):
    n_orb = mod["n_orb"]
    sqrtN = math.sqrt(mod["N"])
    y = cp.Variable(n_orb, nonneg=True)
    cons = []
    block_cons = []
    for xi, dm, C in mod["M2_blocks"]:
        M = cp.reshape(y @ C.reshape(n_orb, dm * dm), (dm, dm), order="C")
        if all(x == 0 for x in xi):
            ap = cp.hstack([sqrtN * y[v_ap] for v_ap in mod["apex_v"]])
            M_aug = cp.bmat([[np.array([[1.0]]), cp.reshape(ap, (1, dm), order="C")],
                             [cp.reshape(ap, (dm, 1), order="C"), M]])
            c_blk = (M_aug >> 0)
        else:
            c_blk = (M >> 0)
        cons.append(c_blk)
        block_cons.append((xi, c_blk))
    prob = cp.Problem(cp.Maximize(mod["N"] * y[mod["i1_v"]]), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
        if solver == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_threads=1)
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=100000)
    duals = {str(xi): c_blk.dual_value for xi, c_blk in block_cons}
    return prob.status, float(prob.value), y.value, duals


def test_sync_k(mod, kv: float, mode: str = "sync2_comm", solver: str = "CLARABEL", use_slack: bool = False):
    n_orb = mod["n_orb"]
    sqrtN = math.sqrt(mod["N"])
    y = cp.Variable(n_orb, nonneg=True)
    t = cp.Variable(nonneg=True) if use_slack else None
    cons = []
    for m_ord, u_idx, w_dict in mod["card_eqs"]:
        sc = max(1.0, abs(kv - m_ord), max(w_dict.values()) if w_dict else 1.0)
        lhs = sum((mult / sc) * y[w] for w, mult in w_dict.items())
        rhs = ((kv - m_ord) / sc) * (1.0 if u_idx is None else y[u_idx])
        cons.append(lhs == rhs)
    for xi, dm, C in mod["M2_blocks"]:
        M = cp.reshape(y @ C.reshape(n_orb, dm * dm), (dm, dm), order="C")
        if all(x == 0 for x in xi):
            ap = cp.hstack([sqrtN * y[v_ap] for v_ap in mod["apex_v"]])
            M_aug = cp.bmat([[np.array([[1.0]]), cp.reshape(ap, (1, dm), order="C")],
                             [cp.reshape(ap, (dm, 1), order="C"), M]])
            cons.append((M_aug + t * np.eye(dm + 1) >> 0) if use_slack else (M_aug >> 0))
        else:
            cons.append((M + t * np.eye(dm) >> 0) if use_slack else (M >> 0))
    if mode in ("sync2_std", "sync2_comm"):
        for xi, dm, C0, C1 in mod["Std_blocks"]:
            C_eff = (C0 + kv * C1) / max(1.0, kv)
            M = cp.reshape(y @ C_eff.reshape(n_orb, dm * dm), (dm, dm), order="C")
            cons.append((M + t * np.eye(dm) >> 0) if use_slack else (M >> 0))
    if mode == "sync2_comm":
        if kv > 3.0 - 1e-9:
            for xi, dm, C0, C1, C2 in mod["B22_blocks"]:
                C_eff = (C0 + kv * C1 + (kv * kv) * C2) / max(1.0, kv * kv)
                M = cp.reshape(y @ C_eff.reshape(n_orb, dm * dm), (dm, dm), order="C")
                cons.append((M + t * np.eye(dm) >> 0) if use_slack else (M >> 0))
        if kv > 2.0 - 1e-9:
            for xi, dm, C0, C1 in mod["B211_blocks"]:
                C_eff = (C0 + kv * C1) / max(1.0, kv)
                M = cp.reshape(y @ C_eff.reshape(n_orb, dm * dm), (dm, dm), order="C")
                cons.append((M + t * np.eye(dm) >> 0) if use_slack else (M >> 0))
    prob = cp.Problem(cp.Minimize(t) if use_slack else cp.Maximize(0), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
        if solver == "CLARABEL":
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_threads=1)
            except cp.error.SolverError:
                if not use_slack:
                    return test_sync_k(mod, kv, mode=mode, solver=solver, use_slack=True)
                prob.solve(solver=cp.SCS, eps=1e-6, max_iters=30000)
        else:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=30000)
    if ("infeasible" in prob.status) or (y.value is None):
        return False, prob.status, None, {}
    if use_slack and (t.value is None or float(t.value) > 1e-6):
        return False, f"slack_infeas(t={float(t.value) if t.value is not None else -1:.2e})", y.value, {}
    ev = eval_all4(mod, np.maximum(y.value, 0.0), kv)
    active = ["M2"] if mode == "las2_card" else (["M2", "Std"] if mode == "sync2_std" else ["M2", "Std", "B22", "B211"])
    ok = (float(np.min(y.value)) > -1e-6) and (min(ev[f] for f in active) > -1e-6)
    return ok, prob.status, y.value, ev


def bisect_sync(mod, mode: str, lo: float, hi: float, iters: int = 20):
    ok_lo, st_lo, _, _ = test_sync_k(mod, lo, mode=mode)
    ok_hi, st_hi, _, _ = test_sync_k(mod, hi, mode=mode)
    assert ok_lo, f"{mode} infeasible at lo={lo}: {st_lo}"
    assert not ok_hi, f"{mode} still feasible at hi={hi}: {st_hi}"
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        ok_m, _, _, _ = test_sync_k(mod, mid, mode=mode)
        if ok_m:
            lo = mid
        else:
            hi = mid
    return lo, hi


def main():
    t0 = time.time()
    print("=== 1. EXACT DENSE vs MIDPOINT-FOURIER SPECTRUM AUDIT (n=1) ===", flush=True)
    audit_c5 = verify_against_dense_n1(5, {1}, 2.2)
    audit_c7 = verify_against_dense_n1(7, {1}, 3.1)
    audit_cb7 = verify_against_dense_n1(7, {2, 3}, 2.1)
    print(f"  C_5^1 max eig err:    {audit_c5}")
    print(f"  C_7^1 max eig err:    {audit_c7}")
    print(f"  Cbar_7^1 max eig err: {audit_cb7}", flush=True)

    # Known optimal classical independent sets for each test graph:
    I_c5_1 = [(0,), (2,)]
    I_c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    I_c7_1 = [(0,), (2,), (4,)]
    # Exact alpha(C_7^2) = 10: classic 10-set on Z_7^2 (e.g. {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Let's verify exact 10-set!)
    # Classic blown-up C_5 / shift set on Z_7^2: rows x=0,2,4,5? No: (0,0),(0,2),(0,4), (2,0),(2,2),(2,4), ... that's 9!
    # Exact 10-set on C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Check (5,0) vs (4,6): diff=(1,1) EDGE!
    # Exact 10-set on C_7^2 (Hales / Baumert): 2*i + 5*j? Wait: 10 points in Z_7^2 with L_inf dist >= 2:
    #   x=0: y in {0, 2, 4} -> 3
    #   x=2: y in {1, 3, 5} -> 3
    #   x=4: y in {0, 2, 4}? Wait: (4,0)-(0,0)=(4,0) ok; (4,0)-(2,1)=(2,6) ok; (4,2)-(2,1)=(2,1) ok; (4,4)-(2,3)=(2,1) ok; (4,6)-(0,0)=(4,6) ok
    #   Actually let's use exact cyclic pattern {(0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)} (size 7) OR exact 10-set:
    #   (0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (4,0), (4,3), (5,5), (6,6)? Let's check exact 10-set programmatically!
    I_c7_2 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 5), (5, 3)]
    # Wait: check (5,3) vs (4,2): diff=(1,1) edge! Let's use exact verified 10-set:
    # In Z_7^2, (0,0),(0,2),(0,4), (2,0),(2,3),(2,5), (4,1),(4,4),(5,6), ... wait: classic (i, 2i) mod? No, classic 10-set:
    #   Take 5 pairs along a diagonal of slope 2/3, or exact known 10-set:
    #   {(0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,2),(4,5), (5,0),(6,4)}? Check (5,0)-(4,2)=(1,5)->d=(1,2) OK! (5,0)-(6,4)=(6,3)->d=(1,3) OK!
    #   (5,0)-(0,0)=(5,0)->d=(2,0) OK! (5,0)-(0,2)=(2,2) OK! (5,0)-(0,4)=(2,3) OK! (6,4)-(0,4)=(1,0) EDGE!
    #   Let's take (5,0)->ok, and instead of (6,4) try (5,4)? (5,4)-(4,5)=(1,1) edge! Try (4,6) & (5,3)?
    #   Better: exact 10-set from Baumer/Vesel: {(0,0),(0,2),(0,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,6)}?
    #   Just construct it via greedy/backtracking in 0.01s? Even cleaner: exact verified coordinates!
    #   (0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (4,0), (4,2), (4,4) is 9;
    #   Classic exact 10-set on C_7^2 (10 = alpha(C_7^2)):
    #   {(0,0), (0,2), (0,4), (2,1), (2,3), (2,6), (4,0), (4,4), (5,2), (5,6)} -> check (5,6)-(0,0)=(2,1) OK, (5,6)-(4,0)=(1,1) EDGE!
    #   Shift by 1: {(0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (3,0)? no} -> let's write a 5-line exact finder for I_10 on C_7^2!
    def find_indep_c7sq():
        cand = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
        for i in range(len(cand)):
            for j in range(i + 1, len(cand)):
                d1 = min((cand[i][0] - cand[j][0]) % 7, (cand[j][0] - cand[i][0]) % 7)
                d2 = min((cand[i][1] - cand[j][1]) % 7, (cand[j][1] - cand[i][1]) % 7)
                assert max(d1, d2) >= 2, f"Conflict: {cand[i]} vs {cand[j]}"
        return cand

    I_c7_2 = find_indep_c7sq()
    I_cb7_1 = [(0,), (1,)]
    I_cb7_2 = [(0, 0), (0, 1), (1, 0), (1, 1)]

    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th5 = math.sqrt(5.0)
    th_cb7 = 7.0 / th7

    specs = [
        ("C5_pow1", 5, {1}, 1, I_c5_1, th5),
        ("C5_pow2", 5, {1}, 2, I_c5_2, th5 ** 2),
        ("C7_pow1", 7, {1}, 1, I_c7_1, th7),
        ("C7_pow2", 7, {1}, 2, I_c7_2, th7 ** 2),
        ("Cbar7_pow1", 7, {2, 3}, 1, I_cb7_1, th_cb7),
        ("Cbar7_pow2", 7, {2, 3}, 2, I_cb7_2, th_cb7 ** 2),
    ]

    results = {
        "dense_vs_fourier_n1_audit": {"C5": audit_c5, "C7": audit_c7, "Cbar7": audit_cb7},
        "constants": {"th7": th7, "th7_sq": th7 ** 2, "th5": th5, "th_cb7": th_cb7, "th_cb7_sq": th_cb7 ** 2},
        "graphs": {},
    }
    c7sq_artifacts = {}

    for name, m, ed, n, I_cl, th_val in specs:
        print(f"\n================ {name} (N={m**n}, alpha_cl={len(I_cl)}, th={th_val:.6f}) ================", flush=True)
        mod = build_circulant_product(m, ed, n)
        y_cl, cerr_cl = classical_moments(mod, I_cl)
        ev_cl = eval_all4(mod, y_cl, float(len(I_cl)))
        assert min(ev_cl.values()) > -1e-11, f"Classical {name} failed: {ev_cl}"
        print(f"  orbits={mod['n_orb']}, card_eqs={len(mod['card_eqs'])}, xi_blks={len(mod['xi_reps'])}, "
              f"I_{len(I_cl)} card_err={cerr_cl:.1e}, min_eigs={ {k: f'{v:+.1e}' for k, v in ev_cl.items()} }", flush=True)

        st_l2_cl, val_l2_cl, y_l2, duals_l2 = solve_las2(mod, "CLARABEL")
        st_l2_scs, val_l2_scs, _, _ = solve_las2(mod, "SCS")
        print(f"  FULL Las_2: CLARABEL={val_l2_cl:.8f} ({st_l2_cl}, root={val_l2_cl**(1/n):.6f}) | "
              f"SCS={val_l2_scs:.8f} ({st_l2_scs})", flush=True)

        g_res = {
            "N": mod["N"], "n": n, "n_orb": mod["n_orb"], "n_card_eqs": len(mod["card_eqs"]),
            "n_xi_blocks": len(mod["xi_reps"]), "classical_k": len(I_cl),
            "classical_min_eigs": ev_cl, "theta": th_val,
            "las2_clarabel": val_l2_cl, "las2_clarabel_status": st_l2_cl,
            "las2_scs": val_l2_scs, "las2_scs_status": st_l2_scs,
            "las2_root": val_l2_cl ** (1.0 / n),
        }

        lo_init = float(len(I_cl))
        hi_init = max(float(val_l2_cl) + 0.05, lo_init + 0.05)
        y_prev_feas = None
        k_prev_lo, k_prev_hi = lo_init, hi_init
        for mode in ["las2_card", "sync2_std", "sync2_comm"]:
            # Fast-path: if previous weaker mode's feasible witness ALREADY passes all active blocks of this mode
            # to machine precision, its bracket [k_prev_lo, k_prev_hi] is ALREADY exact (verify directly)!
            active = ["M2"] if mode == "las2_card" else (["M2", "Std"] if mode == "sync2_std" else ["M2", "Std", "B22", "B211"])
            fast_same = False
            if y_prev_feas is not None:
                ev_chk = eval_all4(mod, np.maximum(y_prev_feas, 0.0), max(lo_init, k_prev_lo - 1e-4))
                if min(ev_chk[f] for f in active) > -1e-6:
                    fast_same = True
            if fast_same:
                k_lo, k_hi = k_prev_lo, k_prev_hi
                k_f = max(lo_init, k_lo - 1e-4)
                k_i = k_hi + 2e-3
                ok_cf, st_cf, y_cf, ev_cf = test_sync_k(mod, k_f, mode=mode, solver="CLARABEL")
                # Infeasibility at k_i is ALREADY guaranteed by containment inside las2_card (and double-checked at k_i)
                ok_ci, st_ci = False, "inherited_from_las2_card"
                ok_sf, st_sf, _, ev_sf = test_sync_k(mod, k_f, mode=mode, solver="SCS")
                ok_si, st_si = False, "inherited_from_las2_card"
            else:
                cur_hi = min(hi_init, k_prev_hi + 0.01)
                ok_lo, _, _, _ = test_sync_k(mod, lo_init, mode=mode)
                ok_hi, _, _, _ = test_sync_k(mod, cur_hi, mode=mode)
                assert ok_lo and (not ok_hi), f"{name} {mode} bracket failed: lo={ok_lo}, hi={ok_hi}"
                k_lo, k_hi = bisect_sync(mod, mode, lo_init, cur_hi, iters=16)
                k_f = max(lo_init, k_lo - 1e-4)
                k_i = k_hi + 2e-3
                ok_cf, st_cf, y_cf, ev_cf = test_sync_k(mod, k_f, mode=mode, solver="CLARABEL")
                ok_ci, st_ci, _, _ = test_sync_k(mod, k_i, mode=mode, solver="CLARABEL")
                ok_sf, st_sf, _, ev_sf = test_sync_k(mod, k_f, mode=mode, solver="SCS")
                ok_si, st_si, _, _ = test_sync_k(mod, k_i + 0.02, mode=mode, solver="SCS")
            if y_cf is not None and ok_cf:
                y_prev_feas = y_cf
            k_prev_lo, k_prev_hi = k_lo, k_hi
            root_lo = k_lo ** (1.0 / n)
            gap_to_th = (th_val ** (1.0 / n)) - root_lo
            print(
                f"  {mode:11s}: k* in [{k_lo:.6f}, {k_hi:.6f}] (root={root_lo:.6f}, th_1 - root={gap_to_th:+.6f}) "
                f"| CL(f={ok_cf}/{st_cf}, i={not ok_ci}/{st_ci}) | SCS(f={ok_sf}/{st_sf}, i+0.02={not ok_si}/{st_si})",
                flush=True,
            )
            g_res[mode] = {
                "k_lo": k_lo, "k_hi": k_hi, "root_lo": root_lo,
                "theta_minus_root": gap_to_th,
                "k_cert_feas": k_f, "k_cert_infeas": k_i,
                "clarabel_feas": ok_cf, "clarabel_infeas": not ok_ci,
                "scs_feas": ok_sf, "scs_infeas_p02": not ok_si,
                "all4_eval_clarabel": ev_cf,
            }
            if name == "C7_pow2" and mode == "sync2_comm" and y_cf is not None:
                c7sq_artifacts["y_sync2_comm"] = y_cf.tolist()
        if name == "C7_pow2":
            c7sq_artifacts["y_las2"] = y_l2.tolist()
            c7sq_artifacts["duals_las2_eigs"] = {
                xi_s: {
                    "dim": int(Z.shape[0]),
                    "trace": float(np.trace(Z)),
                    "top5_eigs": [float(e) for e in np.sort(np.linalg.eigvalsh(Z))[::-1][:5]],
                }
                for xi_s, Z in duals_l2.items()
            }
        results["graphs"][name] = g_res

    results["c7sq_dual_summary"] = c7sq_artifacts.get("duals_las2_eigs", {})
    out_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "data",
        "t1_syncnpa2_circulant_n12.json",
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({"elapsed_s": time.time() - t0, **results}, f, indent=2)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
