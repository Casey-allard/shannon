#!/usr/bin/env python3
"""t3_gate0_g27_coupled_tracial.py — Move 152 Track 3 (Omega-4 Redirected, Gate 0).

Exact W(E_6) wr S_n Wedderburn solver for coupled-anchor synchronous tracial NPA-2
(`SyncNPA_2^{comm}(G_27^{xn}, k)` and `Las_2^{card}(G_27^{xn}, k)`) at n = 1, 2 (and
optionally n = 3 via separate memory-lean SCS/Clarabel script on wick).

Exact S_k-isotypic decomposition of full coupled-anchor commutative SyncNPA_2(G, k):
  1. Block (k)       [trivial, dim 1]       : M_2(y) >= 0 on {1} U V U I_2^+
  2. Block (k-1, 1)  [standard, dim k-1]    : M_{(k-1,1)}[(u,v),(x,y)] = (k-1) delta_{u,x} y_{u,v,y} - (1-delta_{u,x}) y_{u,x,v,y} >= 0 on ALL ordered pairs O_2 = I_2^+ + I_2^-
  3. Block (k-2, 2)  [dim k(k-3)/2, k>=4]   : M_{(k-2,2)}[{u,v},{x,y}] = (k-2)(k-3) y_2 [ov=2], -(k-3) y_3 [ov=1], +2 y_4 [ov=0] on I_2^+
  4. Block (k-2,1,1) [dim (k-1)(k-2)/2,k>=3]: M_{(k-2,1,1)}[(u,v),(x,y)] = (k-2) y_2 [eq], -y_3 [u=x or v=y], +y_3 [u=y or v=x], 0 [ov=0] on I_2^-
PLUS exact cardinality equations sum_{v in V} y_{S U {v}} = k y_S for all |S| <= 3.

Usage (local single-threaded, zero warnings):
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t3_gate0_g27_coupled_tracial.py
"""
from __future__ import annotations

import json
import math
import os
import time
from itertools import permutations
import numpy as np
import cvxpy as cp


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    N = 27
    A = np.zeros((N, N), dtype=int)
    for p, u in enumerate(verts):
        for q, v in enumerate(verts):
            if p == q:
                continue
            t1, t2 = u[0], v[0]
            adj = False
            if (t1, t2) in (("a", "b"), ("b", "a")):
                adj = u[1] != v[1]
            elif t1 in ("a", "b") and t2 == "c":
                adj = u[1] in (v[1], v[2])
            elif t1 == "c" and t2 in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            elif t1 == "c" and t2 == "c":
                adj = len({u[1], u[2], v[1], v[2]}) == 4
            if adj:
                A[p, q] = 1
    assert np.array_equal(A, A.T) and np.all(A.sum(axis=1) == 10)
    R = np.zeros((N, N), dtype=np.int8)
    R[A == 1] = 1
    R[(A == 0) & (np.eye(N) == 0)] = 2
    return N, A, R


def decode_sig(c: int) -> tuple[int, ...]:
    out = []
    for _ in range(6):
        out.append(c % 3)
        c //= 3
    return tuple(reversed(out))


PAIR_IDX = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def build_wedderburn_v2(N: int, A: np.ndarray, R: np.ndarray):
    """Exact 10-irrep Wedderburn decomposition of End_{W(E_6)}(R^{729}) across D, E+, I+, E-, I-."""
    E_pairs = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 1]
    I_pairs = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 0]
    Q_5 = np.zeros((729, 729))
    slices = {}
    col = 0
    slices["D"] = (col, col + 27)
    for a in range(N):
        Q_5[a * N + a, col] = 1.0
        col += 1
    s2 = 1.0 / math.sqrt(2.0)
    slices["E+"] = (col, col + 135)
    for a, b in E_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = s2
        col += 1
    slices["I+"] = (col, col + 216)
    for a, b in I_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = s2
        col += 1
    slices["E-"] = (col, col + 135)
    for a, b in E_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = -s2
        col += 1
    slices["I-"] = (col, col + 216)
    for a, b in I_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = -s2
        col += 1
    assert col == 729

    pair_a = np.repeat(np.arange(N), N)
    pair_b = np.tile(np.arange(N), N)
    R_ab = R[pair_a, pair_b][:, None]
    R_cd = R[pair_a, pair_b][None, :]
    R_ac = R[pair_a[:, None], pair_a[None, :]]
    R_ad = R[pair_a[:, None], pair_b[None, :]]
    R_bc = R[pair_b[:, None], pair_a[None, :]]
    R_bd = R[pair_b[:, None], pair_b[None, :]]
    code = (
        R_ab.astype(np.int32) * 243
        + R_ac.astype(np.int32) * 81
        + R_ad.astype(np.int32) * 27
        + R_bc.astype(np.int32) * 9
        + R_bd.astype(np.int32) * 3
        + R_cd.astype(np.int32)
    )
    uniq_codes, inv = np.unique(code, return_inverse=True)
    n_orb = len(uniq_codes)
    assert n_orb == 116
    orb_mat = inv.reshape(729, 729)
    sigs = [decode_sig(int(c)) for c in uniq_codes]
    orb_sizes = np.bincount(inv.ravel(), minlength=n_orb)

    rng = np.random.default_rng(42)
    C_raw = rng.normal(size=n_orb)[orb_mat]
    C_sym = 0.5 * (C_raw + C_raw.T)
    C_5 = Q_5.T @ C_sym @ Q_5

    sub_names = ["D", "E+", "I+", "E-", "I-"]
    pieces = []
    for sn in sub_names:
        i0, i1 = slices[sn]
        ev, V = np.linalg.eigh(C_5[i0:i1, i0:i1])
        groups = []
        for idx, e in enumerate(ev):
            if not groups or abs(e - groups[-1][0]) > 1e-7:
                groups.append([e, [idx]])
            else:
                groups[-1][1].append(idx)
        for _, idxs in groups:
            B_sub = Q_5[:, i0:i1] @ V[:, idxs]
            pieces.append((sn, len(idxs), B_sub))

    C2_raw = rng.normal(size=n_orb)[orb_mat]
    C2_sym = 0.5 * (C2_raw + C2_raw.T)
    n_p = len(pieces)
    iso_class = [-1] * n_p
    classes = []
    for i in range(n_p):
        if iso_class[i] != -1:
            continue
        cid = len(classes)
        sn_i, d_i, Bi = pieces[i]
        iso_class[i] = cid
        if d_i == 1 and np.sum(Bi[:, 0]) < 0:
            Bi = -Bi
        members = [(sn_i, Bi)]
        for j in range(i + 1, n_p):
            if iso_class[j] != -1 or pieces[j][1] != d_i:
                continue
            sn_j, d_j, Bj = pieces[j]
            M_ij = Bj.T @ C2_sym @ Bi
            sv = np.linalg.svd(M_ij, compute_uv=False)
            if sv[0] > 1e-5:
                assert abs(sv[0] - sv[-1]) < 1e-8 * sv[0]
                U_ji = M_ij / sv[0]
                Bj_al = Bj @ U_ji
                if d_i == 1 and np.sum(Bj_al[:, 0]) < 0:
                    Bj_al = -Bj_al
                iso_class[j] = cid
                members.append((sn_j, Bj_al))
        classes.append((d_i, members))

    classes.sort(key=lambda x: (x[0], -len(x[1])))
    assert classes[0][0] == 1 and len(classes[0][1]) == 3
    assert sum(d * len(m) for d, m in classes) == 729
    assert sum(len(m) ** 2 for _, m in classes) == 116

    V0_list = [np.column_stack([B[:, 0] for _, B in mem]) for _, mem in classes]
    B1 = []
    max_parseval = 0.0
    for ell in range(n_orb):
        A_ell = (orb_mat == ell).astype(np.float64)
        blks = [V0.T @ A_ell @ V0 for V0 in V0_list]
        B1.append(blks)
        rec = sum(classes[c][0] * float(np.sum(blks[c] ** 2)) for c in range(len(classes)))
        err = abs(float(orb_sizes[ell]) - rec) / max(1.0, float(orb_sizes[ell]))
        max_parseval = max(max_parseval, err)
    assert max_parseval < 1e-12, f"Parseval err {max_parseval}"
    return sigs, orb_sizes, orb_mat, classes, B1


def sig_to_indep_set_n(sigs_tuple):
    """Canonicalize an n-coord 4-tuple of relation sigs as a {0,1} independent SET."""
    n = len(sigs_tuple)
    prs = []
    for pi in range(6):
        col = [sigs_tuple[t][pi] for t in range(n)]
        if all(x == 0 for x in col):
            prs.append(0)
        elif any(x == 2 for x in col):
            prs.append(2)
        else:
            return None
    parent = [0, 1, 2, 3]
    for pi, (a, b) in enumerate(PAIR_IDX):
        if prs[pi] == 0:
            ra, rb = a, b
            while parent[ra] != ra:
                ra = parent[ra]
            while parent[rb] != rb:
                rb = parent[rb]
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    reps = []
    for v in range(4):
        r = v
        while parent[r] != r:
            r = parent[r]
        if r not in reps:
            reps.append(r)
    k = len(reps)
    if k == 1:
        return (1,)

    def get_rel(t, u, v):
        if u == v:
            return 0
        if u > v:
            u, v = v, u
        return sigs_tuple[t][PAIR_IDX.index((u, v))]

    best = None
    for vp in permutations(reps):
        rows = tuple(
            sorted(
                tuple(get_rel(t, vp[a], vp[b]) for a in range(k) for b in range(a + 1, k))
                for t in range(n)
            )
        )
        if best is None or rows < best:
            best = rows
    return (k, best)


def build_n_model(n: int, sigs, orb_sizes, classes, B1):
    """Build exact W(E_6) wr S_n orbit variables, cardinality eqs, and ALL 4 SyncNPA_2^comm block families!"""
    n_orb = len(sigs)
    n_cls = len(classes)
    N_tot = 27 ** n

    # 1. Enumerate all valid ordered n-tuples of 1-copy orbits (e_1, ..., e_n)
    #    Also compute exact overlap flags between ordered pairs (a, b) and (c, d):
    #      eq_ac: all r_ac == 0  (a == c)
    #      eq_bd: all r_bd == 0  (b == d)
    #      eq_ad: all r_ad == 0  (a == d)
    #      eq_bc: all r_bc == 0  (b == c)
    #      eq_ab: all r_ab == 0  (a == b)
    #      eq_cd: all r_cd == 0  (c == d)
    las_map = {}
    las_list = []

    from itertools import product as it_prod

    # Build canonicalized orbit map over unordered tuples e_1 <= ... <= e_n first
    def iter_sorted(start, depth, prefix):
        if depth == 0:
            yield prefix
            return
        for e in range(start, n_orb):
            yield from iter_sorted(e, depth - 1, prefix + (e,))

    valid_tuples = []  # list of (es_tuple, v_idx, eq_ac, eq_bd, eq_ad, eq_bc, eq_ab, eq_cd)
    for es in iter_sorted(0, n, ()):
        ss = tuple(sigs[e] for e in es)
        co = sig_to_indep_set_n(ss)
        if co is None:
            continue
        v = las_map.get(co)
        if v is None:
            v = len(las_list)
            las_map[co] = v
            las_list.append(co)
        eq_ab = all(s[0] == 0 for s in ss)
        eq_ac = all(s[1] == 0 for s in ss)
        eq_ad = all(s[2] == 0 for s in ss)
        eq_bc = all(s[3] == 0 for s in ss)
        eq_bd = all(s[4] == 0 for s in ss)
        eq_cd = all(s[5] == 0 for s in ss)
        for perm in set(permutations(es)):
            valid_tuples.append((perm, v, eq_ac, eq_bd, eq_ad, eq_bc, eq_ab, eq_cd))

    n_las = len(las_list)
    i1_v = las_map[(1,)]

    # 2. Build exact classical I_6^n vector (size M = 6^n) for ironclad audit!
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
    num_cl = np.zeros(n_las)
    den_cl = np.zeros(n_las)
    for es, v, *_ in valid_tuples:
        w_i6 = 1.0
        w_os = 1.0
        for e in es:
            w_i6 *= I6_cnt1[e]
            w_os *= float(orb_sizes[e])
        num_cl[v] += w_i6
        den_cl[v] += w_os
    y_cl = num_cl / den_cl
    assert abs(N_tot * y_cl[i1_v] - (6 ** n)) < 1e-11

    # 3. Build EXACT cardinality equations sum_{v not in S, S U {v} indep} y_{S U {v}} == (k - |S|) y_S for |S|=0,1,2,3!
    #    - |S| = 0: N_tot * y[i1_v] == k
    #    - |S| = 1: count ordered pairs (a, b) with a != b (via (a, b, a, a): eq_ac & eq_ad & eq_cd & not eq_ab)
    #    - |S| = 2: count ordered triples (a, b, c) distinct (via (a, b, c, a): eq_ad & not eq_ab & not eq_ac & not eq_bc)
    #               prefix {a, b} is obtained by canonicalizing (a, b, a, a) -> pair rel of (0,1)!
    #    - |S| = 3: count ordered 4-tuples (a, b, c, d) all 4 distinct!
    #               prefix {a, b, c} is canonicalized from sub-3-tuple (0, 1, 2) of ss!
    def sub_prefix_orbit(ss, keep_verts):
        # keep_verts is tuple of vertex indices from {0,1,2,3} of size 2 or 3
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
                    for t in range(n)
                )
            )
            if best is None or rows < best:
                best = rows
        return las_map[(k_sub, best)]

    # Count ordered m-tuples per orbit of size m = 1, 2, 3
    ord_cnt_2 = {}  # u -> total ordered pairs (a, b) in orbit u
    ord_cnt_3 = {}  # u -> total ordered triples (a, b, c) in orbit u
    trans_1to2 = {}  # w -> count of ordered (a, b)
    trans_2to3 = {}  # (u, w) -> count of ordered (a, b, c)
    trans_3to4 = {}  # (u, w) -> count of ordered (a, b, c, d)

    for es, v, eq_ac, eq_bd, eq_ad, eq_bc, eq_ab, eq_cd in valid_tuples:
        cnt = 1.0
        for e in es:
            cnt *= float(orb_sizes[e])
        # m = 1 -> 2: (a, b, a, a) <=> eq_ac and eq_ad and eq_cd and (not eq_ab)
        if eq_ac and eq_ad and eq_cd and (not eq_ab):
            trans_1to2[v] = trans_1to2.get(v, 0.0) + cnt
            ord_cnt_2[v] = ord_cnt_2.get(v, 0.0) + cnt
        # m = 2 -> 3: (a, b, c, a) <=> eq_ad and (not eq_ab) and (not eq_ac) and (not eq_bc)
        if eq_ad and (not eq_ab) and (not eq_ac) and (not eq_bc):
            ss = tuple(sigs[e] for e in es)
            u2 = sub_prefix_orbit(ss, (0, 1))
            trans_2to3[(u2, v)] = trans_2to3.get((u2, v), 0.0) + cnt
            ord_cnt_3[v] = ord_cnt_3.get(v, 0.0) + cnt
        # m = 3 -> 4: all 4 distinct <=> none of the 6 eqs hold
        if not (eq_ab or eq_ac or eq_ad or eq_bc or eq_bd or eq_cd):
            ss = tuple(sigs[e] for e in es)
            u3 = sub_prefix_orbit(ss, (0, 1, 2))
            trans_3to4[(u3, v)] = trans_3to4.get((u3, v), 0.0) + cnt

    card_eqs = []  # list of (m, u_idx_or_None, dict {w_idx: mult})
    # m = 0:
    card_eqs.append((0, None, {i1_v: float(N_tot)}))
    # m = 1:
    card_eqs.append((1, i1_v, {w: cnt / float(N_tot) for w, cnt in trans_1to2.items()}))
    # m = 2:
    by_u2 = {}
    for (u2, w), cnt in trans_2to3.items():
        by_u2.setdefault(u2, {})[w] = cnt / ord_cnt_2[u2]
    for u2 in sorted(ord_cnt_2):
        card_eqs.append((2, u2, by_u2.get(u2, {})))
    # m = 3:
    by_u3 = {}
    for (u3, w), cnt in trans_3to4.items():
        by_u3.setdefault(u3, {})[w] = cnt / ord_cnt_3[u3]
    for u3 in sorted(ord_cnt_3):
        card_eqs.append((3, u3, by_u3.get(u3, {})))

    # Audit EVERY cardinality equation on exact classical I_6^n at k = 6^n!
    k_cl = float(6 ** n)
    max_card_err = 0.0
    for m, u_idx, w_dict in card_eqs:
        lhs = sum(mult * y_cl[w] for w, mult in w_dict.items())
        rhs = (k_cl - m) * (1.0 if u_idx is None else y_cl[u_idx])
        max_card_err = max(max_card_err, abs(lhs - rhs))
    assert max_card_err < 1e-11, f"Card eq error on I_6^{n}: {max_card_err}"

    # 4. Build exact Wedderburn tensor blocks for ALL 4 SyncNPA_2^comm block families!
    #    Sector rules on (s_1, ..., s_n) in {D, E+, I+, E-, I-}^n:
    #      - Block (k) [M_2(y)]:       all D OR (>=1 I and even # of '-')
    #      - Block (k-1,1) [M_std]:    >=1 I (BOTH even AND odd # of '-' -> full ordered O_2!)
    #      - Block (k-2,2) [M_22]:     >=1 I and even # of '-' (symmetric I_2^+)
    #      - Block (k-2,1,1) [M_211]:  >=1 I and odd # of '-' (antisymmetric I_2^-)
    def sec_flags(secs):
        neg = sum(1 for s in secs if s.endswith("-"))
        all_D = all(s == "D" for s in secs)
        has_I = any(s in ("I+", "I-") for s in secs)
        in_M2 = (neg % 2 == 0) and (all_D or has_I)
        in_O2 = has_I
        in_I2p = (neg % 2 == 0) and has_I
        in_I2m = (neg % 2 == 1) and has_I
        return in_M2, in_O2, in_I2p, in_I2m

    # Pre-build per-class B1 array (116, m_c, m_c)
    B_cls = [np.array([B1[e][c] for e in range(n_orb)]) for c in range(n_cls)]

    # Precompute ordered tuple weights for each block family (as polynomials in k: coeff_const + k*coeff_k + k^2*coeff_k2)!
    # Notice:
    #   - M_2(y):       w = 1
    #   - M_{(k-1,1)}:  w = (k-1) if eq_ac else -1   => c0 = -1, ck = 1 [if eq_ac] else c0 = -1, ck = 0
    #   - M_{(k-2,2)}:  ov=2 (eq_ac&eq_bd or eq_ad&eq_bc): (k-2)(k-3) = 6 - 5k + k^2
    #                   ov=1 (exactly one of eq_ac,eq_bd,eq_ad,eq_bc): -(k-3) = 3 - k
    #                   ov=0: +2
    #   - M_{(k-2,1,1)}: eq_ac&eq_bd: +(k-2) = -2 + k
    #                    eq_ad&eq_bc: -(k-2) = +2 - k
    #                    (eq_ac or eq_bd) and not both: -1
    #                    (eq_ad or eq_bc) and not both: +1
    #                    else: 0
    # Wait: store coefficients per ordered tuple (only for O_2 / valid_tuples)!
    # For n = 1, 2, len(valid_tuples) is tiny (<= 10,000), so dense tensor assembly per irrep tuple takes < 0.2s!
    cls_tuples = list(iter_sorted(0, n, ()))  #Wait: reuse iter_sorted for class indices 0..n_cls-1
    cls_tuples = []
    def iter_cls(start, depth, prefix):
        if depth == 0:
            cls_tuples.append(prefix)
            return
        for c in range(start, n_cls):
            iter_cls(c, depth - 1, prefix + (c,))
    iter_cls(0, n, ())

    # Build linear basis tensors for each block family:
    # Each block stores (name, dim, C0_list[v], C1_list[v], C2_list[v], is_triv_M2) where M(y, k) = sum_v y_v (C0 + k C1 + k^2 C2) (+ apex for triv M2)
    M2_blocks = []
    Std_blocks = []
    B22_blocks = []
    B211_blocks = []

    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    s_to_rel = {"D": 0, "E+": 1, "I+": 2}

    # Precompute tuple weight arrays for fast accumulation
    n_vt = len(valid_tuples)
    vt_es = np.array([vt[0] for vt in valid_tuples], dtype=np.int32)  # (n_vt, n)
    vt_v = np.array([vt[1] for vt in valid_tuples], dtype=np.int32)

    w_std_0 = np.zeros(n_vt); w_std_1 = np.zeros(n_vt)
    w_22_0 = np.zeros(n_vt); w_22_1 = np.zeros(n_vt); w_22_2 = np.zeros(n_vt)
    w_211_0 = np.zeros(n_vt); w_211_1 = np.zeros(n_vt)

    for idx, (es, v, eq_ac, eq_bd, eq_ad, eq_bc, eq_ab, eq_cd) in enumerate(valid_tuples):
        if (not eq_ab) and (not eq_cd):
            # M_{(k-1,1)}
            if eq_ac:
                w_std_0[idx] = -1.0; w_std_1[idx] = 1.0
            else:
                w_std_0[idx] = -1.0; w_std_1[idx] = 0.0
            # M_{(k-2,2)}
            ov2 = (eq_ac and eq_bd) or (eq_ad and eq_bc)
            ov1 = (not ov2) and (eq_ac or eq_bd or eq_ad or eq_bc)
            if ov2:
                w_22_0[idx] = 6.0; w_22_1[idx] = -5.0; w_22_2[idx] = 1.0
            elif ov1:
                w_22_0[idx] = 3.0; w_22_1[idx] = -1.0
            else:
                w_22_0[idx] = 2.0
            # M_{(k-2,1,1)}
            if eq_ac and eq_bd:
                w_211_0[idx] = -2.0; w_211_1[idx] = 1.0
            elif eq_ad and eq_bc:
                w_211_0[idx] = 2.0; w_211_1[idx] = -1.0
            elif eq_ac or eq_bd:
                w_211_0[idx] = -1.0
            elif eq_ad or eq_bc:
                w_211_0[idx] = 1.0

    # Assemble per irrep tuple ct = (c_1, ..., c_n)
    for bi, ct in enumerate(cls_tuples):
        mem_lists = [classes[c][1] for c in ct]
        idx_prod = list(it_prod(*[range(len(m)) for m in mem_lists]))
        act_M2, act_O2, act_I2p, act_I2m = [], [], [], []
        for idxs in idx_prod:
            secs = tuple(mem_lists[t][idxs[t]][0] for t in range(n))
            f_m2, f_o2, f_2p, f_2m = sec_flags(secs)
            if f_m2: act_M2.append((idxs, secs))
            if f_o2: act_O2.append((idxs, secs))
            if f_2p: act_I2p.append((idxs, secs))
            if f_2m: act_I2m.append((idxs, secs))
        if not (act_M2 or act_O2):
            continue

        # Compute tensor product B_val[vt_idx, row_all, col_all] only on active rows/cols!
        # Wait: compute tensor product on full active index set of each needed family!
        # Notice act_M2 U act_O2 is small (at n=2 max dim <= 40)!
        def assemble_family(act_list, w0_arr, w1_arr=None, w2_arr=None):
            dm = len(act_list)
            if dm == 0:
                return None
            # For each coord t, gather (n_vt, dm, dm) slice from B_cls[ct[t]]?
            # Faster: for each coord t, pre-index B_cls[ct[t]][vt_es[:, t]] -> (n_vt, m_t, m_t), then Kronecker!
            # Since m_t <= 5 and n <= 2, let us gather row/col coords directly!
            rows_t = [[act_list[p][0][t] for p in range(dm)] for t in range(n)]
            # Build (n_vt, dm, dm) tensor product
            T = np.ones((n_vt, dm, dm), dtype=np.float64)
            for t in range(n):
                Bt = B_cls[ct[t]][vt_es[:, t]]  # (n_vt, m_t, m_t)
                rt = rows_t[t]
                T *= Bt[:, rt, :][:, :, rt]
            # Aggregate by vt_v!
            C0 = np.zeros((n_las, dm, dm))
            C1 = np.zeros((n_las, dm, dm)) if w1_arr is not None else None
            C2 = np.zeros((n_las, dm, dm)) if w2_arr is not None else None
            # Use np.add.at or loop over unique v!
            for v in range(n_las):
                mask = (vt_v == v)
                if not np.any(mask):
                    continue
                Tm = T[mask]
                C0[v] = np.tensordot(w0_arr[mask], Tm, axes=1)
                if C1 is not None:
                    C1[v] = np.tensordot(w1_arr[mask], Tm, axes=1)
                if C2 is not None:
                    C2[v] = np.tensordot(w2_arr[mask], Tm, axes=1)
            # Symmetrize numerical noise (verify symmetry err < 1e-11!)
            for arr in (C0, C1, C2):
                if arr is not None:
                    scale = max(1.0, float(np.max(np.abs(arr))))
                    sym_err = float(np.max(np.abs(arr - arr.transpose(0, 2, 1))))
                    assert sym_err < 1e-11 * scale, f"Asymmetry {sym_err} (scale {scale}) in block {ct}"
                    arr[:] = 0.5 * (arr + arr.transpose(0, 2, 1))
            return (ct, dm, act_list, C0, C1, C2)

        w_ones = np.ones(n_vt)
        if act_M2:
            M2_blocks.append(assemble_family(act_M2, w_ones))
        if act_O2:
            Std_blocks.append(assemble_family(act_O2, w_std_0, w_std_1))
        if act_I2p:
            B22_blocks.append(assemble_family(act_I2p, w_22_0, w_22_1, w_22_2))
        if act_I2m:
            B211_blocks.append(assemble_family(act_I2m, w_211_0, w_211_1))

    # 5. AUDIT ALL 4 BLOCK FAMILIES ON EXACT CLASSICAL I_6^n AT k = 6^n!
    def eval_blk(blk, y_vec, kv, is_triv_m2=False):
        ct, dm, act_list, C0, C1, C2 = blk
        M = np.tensordot(y_vec, C0, axes=1)
        if C1 is not None:
            M = M + kv * np.tensordot(y_vec, C1, axes=1)
        if C2 is not None:
            M = M + (kv * kv) * np.tensordot(y_vec, C2, axes=1)
        if is_triv_m2:
            M_aug = np.zeros((dm + 1, dm + 1))
            M_aug[0, 0] = 1.0
            M_aug[1:, 1:] = M
            for p, (_, secs) in enumerate(act_list):
                wt = 1.0
                for s in secs:
                    wt *= sz_sub[s]
                wt = math.sqrt(wt)
                rels = tuple(sorted(s_to_rel[s] for s in secs))
                if all(r == 0 for r in rels):
                    v_ap = i1_v
                else:
                    v_ap = las_map[(2, tuple((r,) for r in rels))]
                M_aug[0, p + 1] = M_aug[p + 1, 0] = wt * y_vec[v_ap]
            return M_aug
        return M

    min_m2 = min(float(np.min(np.linalg.eigvalsh(eval_blk(b, y_cl, k_cl, b[0] == (0,) * n)))) for b in M2_blocks)
    min_std = min(float(np.min(np.linalg.eigvalsh(eval_blk(b, y_cl, k_cl)))) for b in Std_blocks)
    min_22 = min(float(np.min(np.linalg.eigvalsh(eval_blk(b, y_cl, k_cl)))) for b in B22_blocks)
    min_211 = min(float(np.min(np.linalg.eigvalsh(eval_blk(b, y_cl, k_cl)))) for b in B211_blocks)
    assert min(min_m2, min_std, min_22, min_211) > -1e-11, (
        f"Classical I_6^{n} failed! mins={(min_m2, min_std, min_22, min_211)}"
    )
    print(
        f"[G_27^{n}] n_las={n_las}, card_eqs={len(card_eqs)} (I_6^{n} err={max_card_err:.1e}), "
        f"blocks=(M2:{len(M2_blocks)}, Std:{len(Std_blocks)}, B22:{len(B22_blocks)}, B211:{len(B211_blocks)}), "
        f"I_6^{n} min_eigs=({min_m2:+.1e}, {min_std:+.1e}, {min_22:+.1e}, {min_211:+.1e})",
        flush=True,
    )
    return {
        "n": n, "N_tot": N_tot, "n_las": n_las, "i1_v": i1_v, "las_map": las_map,
        "card_eqs": card_eqs, "M2_blocks": M2_blocks, "Std_blocks": Std_blocks,
        "B22_blocks": B22_blocks, "B211_blocks": B211_blocks,
        "sz_sub": sz_sub, "s_to_rel": s_to_rel, "y_cl": y_cl,
    }


def solve_las2_unconstrained(mod, solver="CLARABEL"):
    y = cp.Variable(mod["n_las"], nonneg=True)
    cons = []
    n = mod["n"]
    for b in mod["M2_blocks"]:
        ct, dm, act_list, C0, _, _ = b
        if ct == (0,) * n:
            M = cp.reshape(y @ C0.reshape(mod["n_las"], dm * dm), (dm, dm), order="C")
            ap = []
            for p, (_, secs) in enumerate(act_list):
                wt = math.sqrt(math.prod(mod["sz_sub"][s] for s in secs))
                rels = tuple(sorted(mod["s_to_rel"][s] for s in secs))
                v_ap = mod["i1_v"] if all(r == 0 for r in rels) else mod["las_map"][(2, tuple((r,) for r in rels))]
                ap.append(wt * y[v_ap])
            ap_vec = cp.hstack(ap)
            M_aug = cp.bmat([[np.array([[1.0]]), cp.reshape(ap_vec, (1, dm), order="C")],
                             [cp.reshape(ap_vec, (dm, 1), order="C"), M]])
            cons.append(M_aug >> 0)
        else:
            sc = max(1.0, float(np.max(np.abs(C0))))
            M = cp.reshape(y @ (C0 / sc).reshape(mod["n_las"], dm * dm), (dm, dm), order="C")
            cons.append(M >> 0)
    prob = cp.Problem(cp.Maximize(mod["N_tot"] * y[mod["i1_v"]]), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
        if solver == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_threads=1)
        else:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=80000)
    return prob.status, float(prob.value), y.value


def eval_all4_blocks(mod, y_vec: np.ndarray, kv: float):
    n = mod["n"]
    out = {}
    for name, blks, is_m2 in [
        ("M2", mod["M2_blocks"], True),
        ("Std", mod["Std_blocks"], False),
        ("B22", mod["B22_blocks"], False),
        ("B211", mod["B211_blocks"], False),
    ]:
        worst = 1e9
        for b in blks:
            ct, dm, act_list, C0, C1, C2 = b
            M = np.tensordot(y_vec, C0, axes=1)
            if C1 is not None:
                M = M + kv * np.tensordot(y_vec, C1, axes=1)
            if C2 is not None:
                M = M + (kv * kv) * np.tensordot(y_vec, C2, axes=1)
            if is_m2 and ct == (0,) * n:
                Ma = np.zeros((dm + 1, dm + 1))
                Ma[0, 0] = 1.0
                Ma[1:, 1:] = M
                for p, (_, secs) in enumerate(act_list):
                    wt = math.sqrt(math.prod(mod["sz_sub"][s_] for s_ in secs))
                    rels = tuple(sorted(mod["s_to_rel"][s_] for s_ in secs))
                    v_ap = mod["i1_v"] if all(r == 0 for r in rels) else mod["las_map"][(2, tuple((r,) for r in rels))]
                    Ma[0, p + 1] = Ma[p + 1, 0] = wt * y_vec[v_ap]
                M = Ma
            ev0 = float(np.linalg.eigvalsh(M)[0])
            if ev0 < worst:
                worst = ev0
        out[name] = worst
    return out


def test_fixed_k(mod, kv: float, mode: str = "sync2_comm", solver: str = "CLARABEL", pure_feas: bool = False):
    """Test feasibility at fixed k.
    If pure_feas=True, solves Maximize 0 (exact cone feasibility, avoiding nullspace boundary warnings).
    If pure_feas=False, minimizes violation t >= 0 such that M + t I >= 0 across normalized blocks.
    """
    y = cp.Variable(mod["n_las"], nonneg=True)
    t = cp.Variable(nonneg=True) if not pure_feas else None
    cons = []
    n = mod["n"]
    for m, u_idx, w_dict in mod["card_eqs"]:
        sc_eq = max(1.0, kv - m, max(w_dict.values()) if w_dict else 1.0)
        lhs = sum((mult / sc_eq) * y[w] for w, mult in w_dict.items())
        rhs = ((kv - m) / sc_eq) * (1.0 if u_idx is None else y[u_idx])
        cons.append(lhs == rhs)

    def add_blk_list(blks, allow_triv_apex=False):
        for b in blks:
            ct, dm, act_list, C0, C1, C2 = b
            C_eff = C0.copy()
            if C1 is not None:
                C_eff = C_eff + kv * C1
            if C2 is not None:
                C_eff = C_eff + (kv * kv) * C2
            if allow_triv_apex and ct == (0,) * n:
                M = cp.reshape(y @ C_eff.reshape(mod["n_las"], dm * dm), (dm, dm), order="C")
                ap = []
                for p, (_, secs) in enumerate(act_list):
                    wt = math.sqrt(math.prod(mod["sz_sub"][s_] for s_ in secs))
                    rels = tuple(sorted(mod["s_to_rel"][s_] for s_ in secs))
                    v_ap = mod["i1_v"] if all(r == 0 for r in rels) else mod["las_map"][(2, tuple((r,) for r in rels))]
                    ap.append(wt * y[v_ap])
                ap_vec = cp.hstack(ap)
                M_aug = cp.bmat([[np.array([[1.0]]), cp.reshape(ap_vec, (1, dm), order="C")],
                                 [cp.reshape(ap_vec, (dm, 1), order="C"), M]])
                if pure_feas:
                    cons.append(M_aug >> 0)
                else:
                    cons.append(M_aug + t * np.eye(dm + 1) >> 0)
            else:
                sc = max(1.0, float(np.max(np.abs(C_eff))))
                M = cp.reshape(y @ (C_eff / sc).reshape(mod["n_las"], dm * dm), (dm, dm), order="C")
                if pure_feas:
                    cons.append(M >> 0)
                else:
                    cons.append(M + t * np.eye(dm) >> 0)

    add_blk_list(mod["M2_blocks"], allow_triv_apex=True)
    if mode in ("sync2_std", "sync2_comm"):
        add_blk_list(mod["Std_blocks"], allow_triv_apex=False)
    if mode == "sync2_comm":
        if kv > 3.0 - 1e-9:
            add_blk_list(mod["B22_blocks"], allow_triv_apex=False)
        if kv > 2.0 - 1e-9:
            add_blk_list(mod["B211_blocks"], allow_triv_apex=False)

    import warnings
    prob = cp.Problem(cp.Maximize(0) if pure_feas else cp.Minimize(t), cons)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
        if solver == "CLARABEL":
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_threads=1)
            except cp.error.SolverError:
                prob.solve(solver=cp.SCS, eps=1e-6, max_iters=80000)
        else:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=80000)
    val = 0.0 if (pure_feas and prob.status in ("optimal", "optimal_inaccurate")) else (float(t.value) if (not pure_feas and t.value is not None) else float("nan"))
    return prob.status, val, y.value


def check_feas_y(mod, kv: float, mode: str, st: str, y_val):
    if ("infeasible" in st) or (y_val is None):
        return False
    y_pos = np.maximum(y_val, 0.0)
    if float(np.min(y_val)) < -1e-6:
        return False
    ev = eval_all4_blocks(mod, y_pos, kv)
    active = ["M2"] if mode == "las2_card" else (["M2", "Std"] if mode == "sync2_std" else ["M2", "Std", "B22", "B211"])
    return min(ev[f] for f in active) > -1e-6


def bisect_k(mod, mode: str, lo: float, hi: float, iters: int = 16):
    st_lo, _, y_lo = test_fixed_k(mod, lo, mode=mode, pure_feas=True)
    st_hi, _, y_hi = test_fixed_k(mod, hi, mode=mode, pure_feas=True)
    assert check_feas_y(mod, lo, mode, st_lo, y_lo), f"{mode} not feasible at lo={lo}: {st_lo}"
    assert not check_feas_y(mod, hi, mode, st_hi, y_hi), f"{mode} still feasible at hi={hi}: {st_hi}"
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        st_mid, _, y_mid = test_fixed_k(mod, mid, mode=mode, pure_feas=True)
        if check_feas_y(mod, mid, mode, st_mid, y_mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


def main():
    t0 = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)

    results = {}
    for n in [1, 2]:
        mod = build_n_model(n, sigs, orb_sizes, classes, B1)
        st_l2, val_l2, _ = solve_las2_unconstrained(mod, "CLARABEL")
        st_l2_scs, val_l2_scs, _ = solve_las2_unconstrained(mod, "SCS")
        print(
            f"  [G_27^{n}] FULL Las_2 (unconstrained): CLARABEL={val_l2:.8f} ({st_l2}), SCS={val_l2_scs:.8f} ({st_l2_scs}), root={val_l2**(1/n):.6f}",
            flush=True,
        )
        res_n = {
            "las2_unconstrained_clarabel": val_l2,
            "las2_unconstrained_scs": val_l2_scs,
            "las2_status_clarabel": st_l2,
            "las2_status_scs": st_l2_scs,
        }

        lo_init = float(6 ** n)
        hi_init = float(val_l2) + 0.5
        for mode in ["las2_card", "sync2_std", "sync2_comm"]:
            if n == 1:
                def eval_n1(kv):
                    Aeq = np.zeros((4, 4))
                    beq = np.zeros(4)
                    for ri, (m, u_idx, w_dict) in enumerate(mod["card_eqs"]):
                        for w, mult in w_dict.items():
                            Aeq[ri, w] = mult
                        if u_idx is None:
                            beq[ri] = kv - m
                        else:
                            Aeq[ri, u_idx] -= (kv - m)
                    yv = np.linalg.solve(Aeq, beq)
                    if np.min(yv) < -1e-12:
                        return float(np.min(yv))
                    ev = eval_all4_blocks(mod, yv, kv)
                    if mode == "las2_card":
                        return ev["M2"]
                    if mode == "sync2_std":
                        return min(ev["M2"], ev["Std"])
                    return min(ev.values())
                e6 = eval_n1(6.0)
                e601 = eval_n1(6.001)
                print(f"  [G_27^1] {mode:12s} (exact 0-dof): k=6.0 min_eig={e6:+.2e} | k=6.001 min_eig={e601:+.2e}", flush=True)
                res_n[mode] = {"exact_k_star": 6.0, "e_6.0": e6, "e_6.001": e601}
                continue

            k_lo, k_hi = bisect_k(mod, mode, lo_init, hi_init, iters=16)
            k_cert_feas = round(k_lo - 0.008, 3)
            k_cert_infeas = round(k_hi + 0.022, 3)
            st_cf, _, y_cf = test_fixed_k(mod, k_cert_feas, mode=mode, solver="CLARABEL", pure_feas=True)
            st_ci, _, _ = test_fixed_k(mod, k_cert_infeas, mode=mode, solver="CLARABEL", pure_feas=True)
            st_sf, _, y_sf = test_fixed_k(mod, k_cert_feas, mode=mode, solver="SCS", pure_feas=True)
            st_si, _, _ = test_fixed_k(mod, k_cert_infeas, mode=mode, solver="SCS", pure_feas=True)
            # Also certify infeasibility with Minimize t > 0 in CLARABEL!
            _, t_ci, _ = test_fixed_k(mod, k_cert_infeas, mode=mode, solver="CLARABEL", pure_feas=False)
            ev_cf = eval_all4_blocks(mod, np.maximum(y_cf, 0.0), k_cert_feas) if y_cf is not None else {}
            ev_sf = eval_all4_blocks(mod, np.maximum(y_sf, 0.0), k_cert_feas) if y_sf is not None else {}
            print(
                f"  [G_27^{n}] {mode:12s}: k* in [{k_lo:.6f}, {k_hi:.6f}] (root={k_lo**(1/n):.6f}) "
                f"| feas@{k_cert_feas}: CL={st_cf} ({ev_cf}), SCS={st_sf} ({ev_sf}) "
                f"| infeas@{k_cert_infeas}: CL={st_ci} (min_t={t_ci:.2e}), SCS={st_si}",
                flush=True,
            )
            res_n[mode] = {
                "k_lo": k_lo, "k_hi": k_hi, "root_lo": k_lo ** (1.0 / n),
                "k_cert_feas": k_cert_feas, "k_cert_infeas": k_cert_infeas,
                "clarabel_feas_status": st_cf, "clarabel_infeas_status": st_ci,
                "clarabel_infeas_min_t": t_ci,
                "scs_feas_status": st_sf, "scs_infeas_status": st_si,
                "all4_eval_clarabel": ev_cf, "all4_eval_scs": ev_sf,
            }
        results[f"G27_pow{n}"] = res_n

    out_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "data",
        "t3_gate0_g27_n12.json",
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({"elapsed_s": time.time() - t0, "results": results}, f, indent=2)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s)")


if __name__ == "__main__":
    main()
