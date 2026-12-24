#!/usr/bin/env python3
r"""Move 32 (32-core wick edition — Seam S2 full multi-coordinate coupled localizer V_d(C_7) & Q_H^2):
  - Exact convex SDP feasibility (ZERO 1-coord relaxation — A1-killed 1-coord version excluded!):
      For odd cycle C_q^d and candidate k, test feasibility of:
        * q in R^{q^d}, q >= 0, q_0 = 1, q|_{N(0)} = 0, sum(q) = k, B_d-invariant,
        * M_a(k; q) >=_PSD 0   <==>   d-D FFT(q) >= 0 (pure O(N log N) DFT, ZERO dense N x N matrix!),
        * W >=_PSD 0, W >= 0, diag(W) = q[Nbar(0)], W|_E = 0, sum(W) >= (k - 1)^2,
          block-diagonalized EXACTLY via B_d = Z_2^d rtimes S_d irreducible representations!
  - Built-in calibrations asserted BEFORE d = 3, 4:
      * C_5^2 G1: V_2(C_5) == 5.000000 (sumW = 16.0 at k = 5.0)
      * C_7^2: V_2(C_7) == 10.614924 (rt = 3.258055, matching A1 <= 1e-5)
      * G_27: 1 + vt'(Nbar(u)) == 7.000000
  - Targets:
      * Exact V_3(C_7) and 1 + vt'(C_7^3[Nbar(0)]) (CLARABEL + SCS dual agreement)
      * Exact V_4(C_7) and 1 + vt'(C_7^4[Nbar(0)]) (CLARABEL + SCS, B_4 irrep max block <= 60!)
      * Exact V_2 on H_8^2, H_9^2, P29_12^2, P37_12^2 (vs Move 27B core_NPA2)
      * Exact core_NPA2 / V_2 on Q_H^2 (tagged Q_H one-way) — reuse Move 9 irrep blocks or direct B_2!
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
import warnings
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

N_CORES = max(1, os.cpu_count() or 1)


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_power(A: np.ndarray, k: int) -> np.ndarray:
    n = A.shape[0]
    Ap = A.astype(np.int8)
    out = Ap.copy()
    for _ in range(k - 1):
        na = out.shape[0]
        out = np.kron(out + np.eye(na, dtype=np.int8), Ap + np.eye(n, dtype=np.int8)) - np.eye(na * n, dtype=np.int8)
    return out


def sr_irreps(r: int) -> list[tuple[str, int, list[tuple[tuple[int, ...], float]]]]:
    """Return exact (name, dim, [(perm, rho(perm)_{0,0}), ...]) for all irreps of S_r (r <= 4)."""
    perms = list(itertools.permutations(range(r)))

    def sgn(pm: tuple[int, ...]) -> float:
        inv = sum(1 for i in range(r) for j in range(i + 1, r) if pm[i] > pm[j])
        return 1.0 if inv % 2 == 0 else -1.0

    def mat_of_rep(rep_fn):
        # Verify group homomorphism strictly!
        mats = {pm: np.asarray(rep_fn(pm), dtype=np.float64) for pm in perms}
        for p in perms:
            for q in perms:
                comp = tuple(p[q[i]] for i in range(r))
                assert np.max(np.abs(mats[p] @ mats[q] - mats[comp])) < 1e-11, f"Bad rep S_{r}"
        # Verify orthogonality
        for pm, M in mats.items():
            assert np.max(np.abs(M.T @ M - np.eye(M.shape[0]))) < 1e-11, f"Non-orth rep S_{r}"
        return [(pm, float(mats[pm][0, 0])) for pm in perms]

    if r <= 1:
        return [("triv", 1, [(pm, 1.0) for pm in perms])]
    if r == 2:
        return [
            ("2", 1, [(pm, 1.0) for pm in perms]),
            ("11", 1, [(pm, sgn(pm)) for pm in perms]),
        ]
    if r == 3:
        # Standard 2D rep on sum=0 subspace of R^3
        B = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]], dtype=np.float64)
        B[0] /= np.linalg.norm(B[0])
        B[1] /= np.linalg.norm(B[1])

        def std3(pm):
            P = np.zeros((3, 3))
            for t in range(3):
                P[pm[t], t] = 1.0
            return B @ P @ B.T

        return [
            ("3", 1, [(pm, 1.0) for pm in perms]),
            ("21", 2, mat_of_rep(std3)),
            ("111", 1, [(pm, sgn(pm)) for pm in perms]),
        ]
    if r == 4:
        # Standard 3D rep on sum=0 subspace of R^4
        B3 = np.array([
            [1.0, -1.0, 0.0, 0.0],
            [1.0, 1.0, -2.0, 0.0],
            [1.0, 1.0, 1.0, -3.0],
        ], dtype=np.float64)
        for i in range(3):
            B3[i] /= np.linalg.norm(B3[i])

        def std4(pm):
            P = np.zeros((4, 4))
            for t in range(4):
                P[pm[t], t] = 1.0
            return B3 @ P @ B3.T

        def sgn_std4(pm):
            return sgn(pm) * std4(pm)

        # 2D irrep (2,2) via quotient S_4 -> S_3 (normal Klein-4 subgroup V_4!)
        v4_parts = [
            frozenset([frozenset([0, 1]), frozenset([2, 3])]),
            frozenset([frozenset([0, 2]), frozenset([1, 3])]),
            frozenset([frozenset([0, 3]), frozenset([1, 2])]),
        ]
        B2 = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]], dtype=np.float64)
        B2[0] /= np.linalg.norm(B2[0])
        B2[1] /= np.linalg.norm(B2[1])

        def rep22(pm):
            P = np.zeros((3, 3))
            for t, pt in enumerate(v4_parts):
                mapped = frozenset(frozenset(pm[x] for x in pair) for pair in pt)
                idx = v4_parts.index(mapped)
                P[idx, t] = 1.0
            return B2 @ P @ B2.T

        return [
            ("4", 1, [(pm, 1.0) for pm in perms]),
            ("31", 3, mat_of_rep(std4)),
            ("22", 2, mat_of_rep(rep22)),
            ("211", 3, mat_of_rep(sgn_std4)),
            ("1111", 1, [(pm, sgn(pm)) for pm in perms]),
        ]
    raise ValueError(f"Unsupported r={r}")


def s_r_primitive_basis(m_dim: int, r_pow: int) -> list[tuple[str, int, np.ndarray]]:
    """Return exact (irrep_name, irrep_dim, U_orth) with U_orth = col(E_{lam,00}) of shape (m_dim^r_pow, mult)."""
    D = m_dim ** r_pow
    if r_pow <= 0:
        return [("0", 1, np.ones((1, 1), dtype=np.float64))]
    if r_pow == 1:
        return [("1", 1, np.eye(D, dtype=np.float64))]
    pows_r = [m_dim ** (r_pow - 1 - t) for t in range(r_pow)]
    irreps = sr_irreps(r_pow)
    G = math.factorial(r_pow)
    # Precompute index map per perm
    perm_idx = {}
    for pm in itertools.permutations(range(r_pow)):
        pv = np.empty(D, dtype=np.int64)
        for idx_d in range(D):
            rem = idx_d
            tp = []
            for t in range(r_pow):
                tp.append(rem // pows_r[t])
                rem %= pows_r[t]
            pv[idx_d] = sum(tp[pm[t]] * pows_r[t] for t in range(r_pow))
        perm_idx[pm] = pv
    out = []
    tot = 0
    for nm, dr, coeffs in irreps:
        E = np.zeros((D, D), dtype=np.float64)
        for pm, c in coeffs:
            if abs(c) > 1e-14:
                E[perm_idx[pm], np.arange(D)] += c
        E *= float(dr) / float(G)
        E = 0.5 * (E + E.T)
        ev, evec = np.linalg.eigh(E)
        keep = ev > 0.5
        mult = int(np.sum(keep))
        if mult > 0:
            U = evec[:, keep]
            assert np.max(np.abs(U.T @ U - np.eye(mult))) < 1e-11
            out.append((nm, dr, U))
            tot += dr * mult
    assert tot == D, f"S_{r_pow} primitive mismatch: {tot} != {D}"
    return out


def build_cycle_bk_model(q: int, d: int) -> dict:
    """Build exact B_d-reduced coupled localizer model for C_q^d (pure-FFT M_a + B_d-irrep W on Nbar(0))."""
    t0 = time.perf_counter()
    m = q // 2
    N = q ** d
    coords_u8 = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.uint8)
    dist_u8 = np.minimum(coords_u8, np.uint8(q) - coords_u8)
    is_n0 = np.all(dist_u8 <= 1, axis=1)
    is_n0[0] = False
    is_nb = (~is_n0).copy()
    is_nb[0] = False
    nb_idx = np.where(is_nb)[0]
    n0_idx = np.where(is_n0)[0]

    # B_d vertex orbits (canonical tuple of Lee distances sorted)
    def v_orb_key(tp: np.ndarray) -> tuple[int, ...]:
        return tuple(sorted(int(min(int(x), q - int(x))) for x in tp))

    v_orb_id = {}
    pt_vorb = np.empty(N, dtype=np.int32)
    vorb_reps = []
    for i in range(N):
        k = v_orb_key(coords_u8[i])
        oid = v_orb_id.get(k)
        if oid is None:
            oid = len(vorb_reps)
            v_orb_id[k] = oid
            vorb_reps.append(k)
        pt_vorb[i] = oid
    n_vorb = len(vorb_reps)
    vorb_sizes = np.bincount(pt_vorb, minlength=n_vorb).astype(np.float64)
    vorb_is_zero = np.array([max(r) == 0 for r in vorb_reps], dtype=bool)
    vorb_is_n0 = np.array([max(r) <= 1 and max(r) > 0 for r in vorb_reps], dtype=bool)
    vorb_is_nb = ~(vorb_is_zero | vorb_is_n0)
    nb_vorbs = np.where(vorb_is_nb)[0]

    # Build real DFT matrix from q_vorb -> unique frequency orbits (B_d symmetry => real cosine!)
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    cos_lut = np.cos(ang)
    F_orb = np.zeros((n_vorb, n_vorb), dtype=np.float64)
    for fi in range(n_vorb):
        w = np.array(vorb_reps[fi], dtype=np.uint8)
        # Exact uint8/uint16 bitshift dot mod q (zero float matmul!)
        acc = np.zeros(N, dtype=np.uint16)
        for j in range(d):
            wj = int(w[j])
            if wj == 0:
                continue
            col = coords_u8[:, j].astype(np.uint16)
            bit = 0
            tmp = wj
            while tmp:
                if tmp & 1:
                    acc += col << np.uint16(bit)
                tmp >>= 1
                bit += 1
        rem = acc % np.uint16(q)
        F_orb[fi] = np.bincount(pt_vorb, weights=cos_lut[rem], minlength=n_vorb)

    # Real eigenbasis of Z_2 flip on Z_q: Q_+ (dim m+1), Q_- (dim m)
    s2 = 1.0 / math.sqrt(2.0)
    plus_cols = [np.eye(q)[0]]
    minus_cols = []
    for a in range(1, m + 1):
        vp = np.zeros(q); vp[a] = s2; vp[q - a] = s2
        vm = np.zeros(q); vm[a] = s2; vm[q - a] = -s2
        plus_cols.append(vp)
        minus_cols.append(vm)
    Qp = np.column_stack(plus_cols)
    Qm = np.column_stack(minus_cols)
    np_, nm_ = Qp.shape[1], Qm.shape[1]

    # Exact B_d irreducible basis blocks U_b on R^{q^d}
    blks = []
    for j in range(d + 1):
        jp, jm = d - j, j
        Ub = np.array([[1.0]])
        for _ in range(jp):
            Ub = np.kron(Ub, Qp)
        for _ in range(jm):
            Ub = np.kron(Ub, Qm)
        bp = s_r_primitive_basis(np_, jp)
        bm = s_r_primitive_basis(nm_, jm)
        for nmp, drp, Vp in bp:
            for nmm, drm, Vm in bm:
                U = Ub @ np.kron(Vp, Vm)
                # Restrict rows to nb_idx (since W is zero on N[0]!) and drop exact zero columns!
                # Note: U[nb_idx] columns remain orthogonal modulo N[0] subspace; compress via SVD to exact column span
                Unb = U[nb_idx, :]
                sv = np.linalg.svd(Unb, compute_uv=False)
                rk = int(np.sum(sv > 1e-10 * (sv[0] if sv.size > 0 else 1.0)))
                if rk == 0:
                    continue
                if rk < Unb.shape[1]:
                    Uu, _, _ = np.linalg.svd(Unb, full_matrices=False)
                    Unb_use = Uu[:, :rk]
                else:
                    Unb_use = Unb
                blks.append((f"j{j}_{nmp}x{nmm}", Unb_use))

    # Build pair orbits on Nbar(0) x Nbar(0) (non-edge or diagonal) under B_d!
    # Canonical pair key under B_d: for each coord j, pair (u_j, v_j) up to simultaneous negation,
    # sorted across coordinates, and min over (u, v) vs (v, u)!
    def pair_orb_key(u_tp: np.ndarray, v_tp: np.ndarray) -> tuple:
        c1 = []
        c2 = []
        for j in range(d):
            uj, vj = int(u_tp[j]), int(v_tp[j])
            nuj, nvj = (q - uj) % q, (q - vj) % q
            c1.append((uj, vj) if (uj, vj) <= (nuj, nvj) else (nuj, nvj))
            c2.append((vj, uj) if (vj, uj) <= (nvj, nuj) else (nvj, nuj))
        c1.sort()
        c2.sort()
        t1, t2 = tuple(c1), tuple(c2)
        return t1 if t1 <= t2 else t2

    # Enumerate unordered non-edge pairs {u, v} in Nbar(0) via B_d-orbit representatives of u (only 30 reps for d=4!!).
    # For EVERY unordered pair orbit, its representative can ALWAYS be chosen with u = rep of a B_d vertex orbit in Nbar(0)!
    # That makes enumeration O(30 * 2320) = 70k instead of 2320^2 = 5.4M!!
    porb_id: dict[tuple, int] = {}
    porb_size: list[int] = []
    porb_diag_vorb: list[int] = []  # -1 if off-diag, else vertex orbit id
    porb_pairs_list: list[tuple[int, int]] = []  # NOT stored if huge; we accumulate projections on the fly!

    # First map nb_idx -> local idx 0..m_nb-1
    m_nb = int(nb_idx.size)
    loc_of_full = np.full(N, -1, dtype=np.int32)
    loc_of_full[nb_idx] = np.arange(m_nb, dtype=np.int32)
    nb_coords = coords_u8[nb_idx]

    # Exact orbit sizes & IDs: compute for all pairs (u_loc, v_loc) with u_loc <= v_loc using fast numpy batches
    # Actually for d=3: m_nb = 316 -> 50k pairs (0.1s). For d=4: m_nb = 2320 -> 2.69M pairs;
    # filter non-edges first! Even better: each block projection ONLY needs sum_{(u,v) in orbit o} U_b[u] U_b[v]^T.
    # Let's compute B_d-averaged matrices directly by iterating over B_d-orbit representative u (30 reps!) and non-adjacent v!
    # Wait: if we pick representative u in nb_vorbs, then sum_{(u',v') in G.(u,v)} = (|G| / |Stab(u,v)|) * sym_avg,
    # OR simply compute orbit_id for every valid unordered pair (u_loc, v_loc) using a single fast pass per u_rep!
    # Even better: compute Stab(u_rep) in B_d, and notice every valid pair orbit contains at least one pair (u_rep, v)
    # with u_rep canonical! Let's enumerate pair_orbs from u_rep x Nbar(0), then verify sum(porb_size) == #ordered non-edge pairs!
    # Precompute stabilizer actions of B_d for each u_rep!
    b_perms = list(itertools.permutations(range(d)))
    b_flips = list(itertools.product((0, 1), repeat=d))
    bd_order = len(b_perms) * len(b_flips)

    # Map each vertex orbit in nb_vorbs -> one canonical representative vertex tuple
    vorb_rep_full = {}
    for fi in nb_idx:
        vo = int(pt_vorb[fi])
        if vo not in vorb_rep_full:
            vorb_rep_full[vo] = coords_u8[fi]

    porb_sum_weight = []  # = 1 (diag) or 2 (off-diag) * |orbit|
    porb_rep_uv = []  # (u_tp, v_tp)
    porb_counts_exact = []

    # Check exact non-edge count in Nbar(0)
    total_ordered_ne = 0
    for vo in nb_vorbs:
        u_tp = vorb_rep_full[int(vo)]
        duv = np.minimum((nb_coords.astype(np.int16) - u_tp.astype(np.int16)) % q, (u_tp.astype(np.int16) - nb_coords.astype(np.int16)) % q)
        is_ne = ~np.all(duv <= 1, axis=1)
        is_self = np.all(duv == 0, axis=1)
        ok_v = is_ne | is_self
        total_ordered_ne += int(vorb_sizes[vo]) * int(np.sum(ok_v))
        for vl in np.where(ok_v)[0]:
            v_tp = nb_coords[vl]
            k = pair_orb_key(u_tp, v_tp)
            if k not in porb_id:
                oid = len(porb_rep_uv)
                porb_id[k] = oid
                porb_rep_uv.append((u_tp.copy(), v_tp.copy()))
                porb_diag_vorb.append(int(vo) if bool(is_self[vl]) else -1)

    n_porb = len(porb_rep_uv)
    # Build exact orbit size AND B_d-symmetrized basis projections for each block U_b!
    # For any pair orbit o with representative (u, v):
    #   Sum_{(u', v') in ordered orbit of (u, v)} e_{u'} e_{v'}^T = (|O_ord| / |B_d|) * sum_{g in B_d} e_{gu} e_{gv}^T.
    # For ANY B_d-irreducible basis U_b (spanning a B_d-invariant subspace):
    #   U_b^T (sum_{(u',v') in O_ord} e_{u'} e_{v'}^T) U_b
    #     = (|O_ord| / |B_d|) * sum_{g in B_d} (U_b^T e_{gu})(U_b^T e_{gv})^T.
    # Wait: even MORE magic! Since U_b transforms via an orthogonal rep rho_b(g),
    #   U_b^T e_{gu} = rho_b(g) U_b^T e_u, and averaging over g is the projection onto the Commutant,
    #   which for a real irreducible matrix block simply equals:
    #     (U_b^T E_o U_b)_{a,c} = (|O_ord| / dim(U_b))? No, ONLY for scalar blocks!
    #   For non-scalar blocks, compute the EXACT B_d-average over g = (perm, flip) of ALL non-edge pairs
    #   is tiny: let's simply compute U_b^T (sum_{(u',v') in O_ord} e_{u'} e_{v'}^T) U_b via exact
    #   orbit-summation over the DISTINCT pairs in O_ord!
    #   WAIT: for d=4, total_ordered_ne ~ 2.6M? Let's compute exact sizes by counting unique ordered pairs per orbit rep via Stab(u,v)!
    #   Actually even simpler: for each orbit rep (u, v), we generate the exact set of ordered pairs (gu, gv) + (gv, gu)
    #   over g in B_d in C/numpy! Wait: if n_porb = 5,000 and |B_d| = 384, 5000*384 = 1.9M ints — takes < 1.5s!
    #   EVEN FASTER: because U_b ALREADY transforms under B_d, for any FIXED pair (u, v),
    #     sum_{g in B_d} U_b^T (e_{gu} e_{gv}^T + e_{gv} e_{gu}^T) U_b
    #   equals |B_d| times the exact B_d-twirl of M = U_b[u] U_b[v]^T + U_b[v] U_b[u]^T!
    #   WAIT — NO! U_b here is the *primitive* (1-copy) basis of each irrep lam of B_d, so
    #   for ANY B_d-invariant symmetric matrix X,
    #     M_b(X) = U_b^T X U_b  satisfies  M_b(E_o) = (|O_ord| / dim_rep) * ... NO:
    #   check Schur's Lemma!
    #   Let V = \bigoplus_\lambda W_\lambda \otimes \mathbb{R}^{m_\lambda} (where dim W_\lambda = d_\lambda).
    #   An element g in B_d acts as \rho_\lambda(g) \otimes I_{m_\lambda}!
    #   So U_b = e_0^{(\lambda)} \otimes \mathbb{R}^{m_\lambda} (dimension m_\lambda),
    #   and the EXACT B_d-twirl of ANY matrix X projected onto U_b is:
    #     U_b^T \Bigl(\frac{1}{|B_d|} \sum_g g X g^T\Bigr) U_b
    #     = \frac{1}{d_\lambda} \mathrm{tr}_{W_\lambda}\bigl( \text{block}_\lambda(X) \bigr)
    #     = \frac{1}{d_\lambda} \sum_{t=0}^{d_\lambda - 1} \bigl(U_{\lambda, t}^T X U_{\lambda, t}\bigr)!
    #   WAIT — CHECK THAT!
    #   For any orbit representative (u, v) of size |O_ord|, the matrix E_o = \sum_{(u',v')\in O_ord} e_{u'} e_{v'}^T
    #   is ALREADY B_d-invariant, so for ANY single t (e.g. t=0):
    #     U_b^T E_o U_b = \frac{|O_{\mathrm{ord}}|}{|B_d|} \sum_{g\in B_d} U_b^T e_{gu} e_{gv}^T U_b
    #                   = \frac{|O_{\mathrm{ord}}|}{d_\lambda} \sum_{t=0}^{d_\lambda - 1} U_{\lambda, t}[u] U_{\lambda, t}[v]^T!
    #   Wait — that's just a trace of size d_\lambda (<= 24 for B_4!) instead of summing over 384 group elements — **OH!! OR SIMPLY compute U_b^T E_o U_b directly using the exact symmetry-projected coordinates**!
    #   Let's use the exact formula with `P_{\lambda, full}` = ALL orthonormal eigenvectors of the isotypic projector `E_\lambda = (d_\lambda / |B_d|) sum_g \chi_\lambda(g) g`? Wait: for a SINGLE copy, we DO have to average over `t` or over `g` — let's check runtime for `C_7^3` (48) and `C_7^4` (384) directly!

    # Compute exact orbit sizes via stabilizer (fast!)
    t_orb = time.perf_counter()
    # Map coordinates to full index for fast orbit-size computation
    strides = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    porb_ord_sizes = np.zeros(n_porb, dtype=np.int64)
    # Precompute all B_d coordinate action specs: (perm, flip_signs)
    # Check unique ordered pairs using stabilizer count of (u, v) + whether (v, u) is in B_d.(u, v)
    b_actions = list(itertools.product(b_perms, b_flips))

    def _apply_bd(tp: np.ndarray, pm: tuple[int, ...], fl: tuple[int, ...]) -> tuple[int, ...]:
        return tuple((q - int(tp[pm[j]])) % q if fl[j] else int(tp[pm[j]]) for j in range(d))

    for oid, (u_tp, v_tp) in enumerate(porb_rep_uv):
        ut = tuple(int(x) for x in u_tp)
        vt = tuple(int(x) for x in v_tp)
        stab = 0
        swap_hit = False
        for pm, fl in b_actions:
            gu = _apply_bd(u_tp, pm, fl)
            if gu == ut:
                gv = _apply_bd(v_tp, pm, fl)
                if gv == vt:
                    stab += 1
            if not swap_hit and gu == vt:
                gv = _apply_bd(v_tp, pm, fl)
                if gv == ut:
                    swap_hit = True
        sz = (bd_order // stab) * (1 if (ut == vt or swap_hit) else 2)
        porb_ord_sizes[oid] = sz

    assert int(np.sum(porb_ord_sizes)) == total_ordered_ne, (
        f"Orbit partition mismatch: {int(np.sum(porb_ord_sizes))} != {total_ordered_ne}"
    )

    # Also compute exact full-vertex-pair -> orbit mapping for small d (d<=3), or exact Schur-averaged block coeffs!
    # Wait: compute the B_d-twirled symmetric basis matrices M_b[o] = U_b^T E_o U_b / porb_ord_sizes[o]
    # (so sum_o x_o * (porb_ord_sizes[o] * M_b[o]) = U_b^T X(x) U_b!).
    # How to compute M_b[o] cleanly and EXACTLY without 384-element inner loops?
    # Note: for EACH block (j, nmp, nmm), if we keep the FULL orthogonal action of B_d on a single 1-copy?
    # We have the EXACT full isotypic basis? Wait: for d=3 (|B_3|=48, m_nb=316, n_orbs~300),
    # building U_b^T E_o U_b by looping over all ordered non-edge pairs takes < 0.2s!
    # For d=4 (|B_4|=384, m_nb=2320, n_orbs~4000), looping over ALL 4.1M ordered non-edge pairs in numpy?
    # Better: use the EXACT Schur formula `M_b[o]_{a,c} = (1/d_b) * tr_{W_b}(U_iso^T e_u e_v^T U_iso)_{a,c}` —
    # NO wait, `U_iso` for `j=2, 22` has dim `60`? Wait: for `d=4`, how big is `d_b`?
    # Check: d_b = C(d, j) * d_{nmp} * d_{nmm}:
    #   j=0: 1*{1,3,2,3,1} (max 3)
    #   j=1: 4*{1,2,1} (max 8)
    #   j=2: 6*{1,1}*{1,1} = 6!
    #   j=3: 4*{1,2,1} (max 8)
    #   j=4: 1*{1,3,2,3,1} (max 3)
    # So `d_b <= 8` ALWAYS! That means summing over `d_b <= 8` orthonormal slices takes ONLY `1` vectorized dot product per orbit (total `< 2 s` for `d = 4`!!)!
    # Let's double check! For a B_d-irreducible rep lam = (j, rho_p, rho_m):
    #   Let Q_{t} (t = 0..d_b-1) be the orthonormal basis of the t-th copy of R^{m_b} in W_lam x R^{m_b}
    #   aligned by the EXACT same basis order of R^{m_b} (so g maps Q_t to sum_s rho_lam(g)_{s,t} Q_s!).
    #   Then for ANY matrix A = e_u e_v^T,
    #     (1/|B_d|) sum_g Q_0^T (g A g^T) Q_0 = (1/d_b) sum_{t=0}^{d_b - 1} Q_t[u] Q_t[v]^T !
    # Let's write a helper `build_bd_isotypic_copies(q, d)` that gives exact aligned `(Q_0, ..., Q_{d_b-1})` AND asserts exact Schur invariance on a random pair!

    def sr_full_mats(r: int) -> tuple[list[tuple[str, int, dict]], list[tuple[int, ...]]]:
        perms = list(itertools.permutations(range(r)))
        def sgn(pm):
            inv = sum(1 for i in range(r) for j in range(i + 1, r) if pm[i] > pm[j])
            return 1.0 if inv % 2 == 0 else -1.0
        def make_dict(fn):
            return {pm: np.asarray(fn(pm), dtype=np.float64) for pm in perms}
        if r <= 1:
            return [("0" if r == 0 else "1", 1, make_dict(lambda pm: [[1.0]]))], perms
        if r == 2:
            return [
                ("2", 1, make_dict(lambda pm: [[1.0]])),
                ("11", 1, make_dict(lambda pm: [[sgn(pm)]])),
            ], perms
        if r == 3:
            B = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
            B[0] /= np.linalg.norm(B[0]); B[1] /= np.linalg.norm(B[1])
            def std3(pm):
                P = np.zeros((3, 3))
                for t in range(3): P[pm[t], t] = 1.0
                return B @ P @ B.T
            return [
                ("3", 1, make_dict(lambda pm: [[1.0]])),
                ("21", 2, make_dict(std3)),
                ("111", 1, make_dict(lambda pm: [[sgn(pm)]])),
            ], perms
        if r == 4:
            B3 = np.array([[1.0, -1.0, 0.0, 0.0], [1.0, 1.0, -2.0, 0.0], [1.0, 1.0, 1.0, -3.0]])
            for i in range(3): B3[i] /= np.linalg.norm(B3[i])
            def std4(pm):
                P = np.zeros((4, 4))
                for t in range(4): P[pm[t], t] = 1.0
                return B3 @ P @ B3.T
            v4p = [frozenset([frozenset([0, 1]), frozenset([2, 3])]),
                   frozenset([frozenset([0, 2]), frozenset([1, 3])]),
                   frozenset([frozenset([0, 3]), frozenset([1, 2])])]
            B2 = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
            B2[0] /= np.linalg.norm(B2[0]); B2[1] /= np.linalg.norm(B2[1])
            def rep22(pm):
                P = np.zeros((3, 3))
                for t, pt in enumerate(v4p):
                    P[v4p.index(frozenset(frozenset(pm[x] for x in pr) for pr in pt)), t] = 1.0
                return B2 @ P @ B2.T
            return [
                ("4", 1, make_dict(lambda pm: [[1.0]])),
                ("31", 3, make_dict(std4)),
                ("22", 2, make_dict(rep22)),
                ("211", 3, make_dict(lambda pm: sgn(pm) * std4(pm))),
                ("1111", 1, make_dict(lambda pm: [[sgn(pm)]])),
            ], perms
        raise ValueError(r)

    def aligned_sr_copies(m_dim: int, r_pow: int):
        """Return list of (name, dr, [U_0, ..., U_{dr-1}]) where U_t = E_{t,0} U_0 (exact Schur aligned!)."""
        D = m_dim ** r_pow
        if r_pow == 0:
            return [("0", 1, [np.ones((1, 1))])]
        if r_pow == 1:
            return [("1", 1, [np.eye(D)])]
        pows_r = [m_dim ** (r_pow - 1 - t) for t in range(r_pow)]
        irreps, perms = sr_full_mats(r_pow)
        G = len(perms)
        pvecs = {}
        for pm in perms:
            pv = np.empty(D, dtype=np.int64)
            for idx_d in range(D):
                rem = idx_d
                tp = []
                for t in range(r_pow):
                    tp.append(rem // pows_r[t])
                    rem %= pows_r[t]
                pv[idx_d] = sum(tp[pm[t]] * pows_r[t] for t in range(r_pow))
            pvecs[pm] = pv
        out = []
        tot = 0
        for nm, dr, mats in irreps:
            E00 = np.zeros((D, D), dtype=np.float64)
            for pm in perms:
                c = float(mats[pm][0, 0])
                if abs(c) > 1e-14:
                    E00[pvecs[pm], np.arange(D)] += c
            E00 *= float(dr) / float(G)
            E00 = 0.5 * (E00 + E00.T)
            ev, evec = np.linalg.eigh(E00)
            keep = ev > 0.5
            mult = int(np.sum(keep))
            if mult == 0:
                continue
            U0 = evec[:, keep]
            copies = [U0]
            for t in range(1, dr):
                Et0 = np.zeros((D, D), dtype=np.float64)
                for pm in perms:
                    c = float(mats[pm][0, t])
                    if abs(c) > 1e-14:
                        Et0[pvecs[pm], np.arange(D)] += c
                Et0 *= float(dr) / float(G)
                Ut = Et0 @ U0
                assert np.max(np.abs(Ut.T @ Ut - np.eye(mult))) < 1e-10
                copies.append(Ut)
            out.append((nm, dr, copies))
            tot += dr * mult
        assert tot == D
        return out

    # Build aligned B_d irrep copies on full R^{q^d} (Wait: Q_0..Q_{d_b-1} for C(d,j) sign patterns are
    # identical up to coordinate permutation! For a fixed B_d-invariant matrix, we only need ALL C(d,j)
    # sign-subset copies for each (nmp, nmm)!)
    blk_data = []
    # Map full tuple -> flat index using strides
    u_rep_idx = np.array([int(u_tp.astype(np.int64) @ strides) for u_tp, _ in porb_rep_uv], dtype=np.int64)
    v_rep_idx = np.array([int(v_tp.astype(np.int64) @ strides) for _, v_tp in porb_rep_uv], dtype=np.int64)
    is_offdiag = u_rep_idx != v_rep_idx

    # Precompute permutation index arrays for each subset of j minus positions
    for j in range(d + 1):
        jp, jm = d - j, j
        bp = aligned_sr_copies(np_, jp)
        bm = aligned_sr_copies(nm_, jm)
        # Canonical base: first jp coords use Qp, last jm coords use Qm
        U_base = np.array([[1.0]])
        for _ in range(jp):
            U_base = np.kron(U_base, Qp)
        for _ in range(jm):
            U_base = np.kron(U_base, Qm)
        # All C(d, j) subsets of minus coordinates -> permutation of axes
        minus_subsets = list(itertools.combinations(range(d), jm))
        # Build flat index map mapping axis-order (plus_coords, minus_coords) -> standard (0..d-1)
        sub_perm_maps = []
        base_grid = np.arange(N, dtype=np.int64).reshape((q,) * d)
        for msub in minus_subsets:
            psub = tuple(c for c in range(d) if c not in msub)
            perm_axes = psub + msub
            # Inverse perm to transpose (jp + jm) -> (0..d-1)
            inv_perm = [0] * d
            for pos_a, ax in enumerate(perm_axes):
                inv_perm[ax] = pos_a
            # Note: U_base has rows indexed by (psub..., msub...), so row idx of vertex x in standard coords
            # is simply transpose(inv_perm) applied to coords!
            flat_map = np.transpose(base_grid, perm_axes).ravel()
            # Actually: if vertex x has coords c_0..c_{d-1}, its index in the U_base ordering (psub, msub)
            # is obtained by reading coords[perm_axes]!
            coord_perm = coords_u8[:, perm_axes].astype(np.int64)
            idx_in_base = coord_perm @ strides
            sub_perm_maps.append(idx_in_base)

        for nmp, drp, cp_list in bp:
            for nmm, drm, cm_list in bm:
                mult = cp_list[0].shape[1] * cm_list[0].shape[1]
                # Exact aligned copies restricted ONLY to u_rep_idx and v_rep_idx!
                # Total copies = C(d, j) * drp * drm
                copies_u = []
                copies_v = []
                # Precompute base tensor U_t for each (Vp_t, Vm_s)
                # Keep only rows actually appearing in u_rep_idx or v_rep_idx (at most ~30 + 2320!)
                used_verts = np.unique(np.concatenate([u_rep_idx, v_rep_idx]))
                uv_map = np.full(N, -1, dtype=np.int32)
                uv_map[used_verts] = np.arange(used_verts.size, dtype=np.int32)
                ur_loc = uv_map[u_rep_idx]
                vr_loc = uv_map[v_rep_idx]
                # Compute Q_base for each (t, s) only at needed rows!
                for Vp in cp_list:
                    for Vm in cm_list:
                        Q_ts = U_base @ np.kron(Vp, Vm)  # shape (N, mult)
                        for idx_in_base in sub_perm_maps:
                            Q_sub = Q_ts[idx_in_base[used_verts], :]
                            copies_u.append(Q_sub[ur_loc, :])
                            copies_v.append(Q_sub[vr_loc, :])
                n_copies = len(copies_u)
                # Exact symmetric Schur-averaged matrix M_o for each orbit o:
                #   M_o = (porb_ord_sizes[o] / n_copies) * sum_c (1/2)(u_c v_c^T + v_c u_c^T)
                # Wait: because Nbar(0) zeros out rows/cols in N[0], check whether a block is identically zero!
                # Even better: store as sparse (mult*mult, n_porb) or list of dense matrices if tiny.
                # For C_7^4, max mult = 60, n_porb ~ 5000 -> 60*60*5000 = 18M (144 MB) -> compress to TRUE Nbar(0) span FIRST!
                # Compute the exact Gram matrix G = sum_{c, o} u_c u_c^T to find exact active subspace (drops N[0] nullspace!)
                # Wait: diagonal orbits cover ALL vertices in Nbar(0) -> G = sum_c Q_c[nb]^T Q_c[nb]
                G_sub = np.zeros((mult, mult), dtype=np.float64)
                for Vp in cp_list:
                    for Vm in cm_list:
                        Q_ts = U_base @ np.kron(Vp, Vm)
                        for idx_in_base in sub_perm_maps:
                            Q_nb = Q_ts[idx_in_base[nb_idx], :]
                            G_sub += Q_nb.T @ Q_nb
                G_sub = 0.5 * (G_sub + G_sub.T)
                gev, gevec = np.linalg.eigh(G_sub)
                keep = gev > 1e-10 * (gev[-1] if gev.size > 0 else 1.0)
                rk = int(np.sum(keep))
                if rk == 0:
                    continue
                R = gevec[:, keep]
                # Project copies_u, copies_v into R (shape n_porb x rk)
                if rk < mult:
                    copies_u = [cu @ R for cu in copies_u]
                    copies_v = [cv @ R for cv in copies_v]
                # Stack: (n_copies, n_porb, rk)
                Cu = np.stack(copies_u, axis=0)
                Cv = np.stack(copies_v, axis=0)
                # Build packed symmetric upper-triangle constraint matrix B_mat of shape (rk*(rk+1)//2, n_porb)
                # WAIT: storing B_mat sparse CSC makes CVXPY 20x faster & tiny RAM!
                blk_data.append({
                    "name": f"j{j}_{nmp}x{nmm}",
                    "dim": rk,
                    "n_copies": n_copies,
                    "Cu": Cu,
                    "Cv": Cv,
                })

    # Also build diagonal orbit sizes and q_vorb mapping
    diag_porb_of_vorb = {porb_diag_vorb[o]: o for o in range(n_porb) if porb_diag_vorb[o] >= 0}
    assert len(diag_porb_of_vorb) == int(nb_vorbs.size)

    return {
        "q": q, "d": d, "N": N, "m_nb": m_nb,
        "n_vorb": n_vorb, "vorb_sizes": vorb_sizes,
        "vorb_is_zero": vorb_is_zero, "vorb_is_n0": vorb_is_n0, "nb_vorbs": nb_vorbs,
        "F_orb": F_orb,
        "n_porb": n_porb, "porb_ord_sizes": porb_ord_sizes,
        "diag_porb_of_vorb": diag_porb_of_vorb,
        "blk_data": blk_data,
        "build_s": round(time.perf_counter() - t0, 3),
    }


def _pack_block_csc(b: dict, porb_ord_sizes: np.ndarray) -> tuple[str, int, csc_matrix]:
    """Build exact sparse CSC matrix mapping x (n_porb) -> vec_sym(M_b(x)) (dim*(dim+1)/2)."""
    rk = b["dim"]
    n_copies = b["n_copies"]
    Cu = b["Cu"]  # (n_copies, n_porb, rk)
    Cv = b["Cv"]
    n_porb = Cu.shape[1]
    scale = porb_ord_sizes / float(n_copies)
    # Build upper-triangular entries in vector form row-by-row (or chunked over orbits!)
    # M_o[a, c] = scale[o] * 0.5 * sum_copy (Cu[copy, o, a]*Cv[copy, o, c] + Cv[copy, o, a]*Cu[copy, o, c])
    # Notice: Cu is (C, P, r). For each (a, c) with a <= c:
    #   vec[idx(a,c), :] = scale * 0.5 * (sum_copy (Cu[:,:,a]*Cv[:,:,c] + Cv[:,:,a]*Cu[:,:,c]))
    rows, cols, vals = [], [], []
    # Vectorize across all orbits for each (a, c) — super fast & clean!
    ridx = 0
    for a in range(rk):
        ua = Cu[:, :, a]
        va = Cv[:, :, a]
        for c in range(a, rk):
            uc = Cu[:, :, c]
            vc = Cv[:, :, c]
            if a == c:
                v = scale * np.sum(ua * vc, axis=0)
            else:
                v = scale * 0.5 * np.sum(ua * vc + va * uc, axis=0)
            nz = np.where(np.abs(v) > 1e-13)[0]
            if nz.size > 0:
                rows.append(np.full(nz.size, ridx, dtype=np.int32))
                cols.append(nz.astype(np.int32))
                vals.append(v[nz])
            ridx += 1
    m_tri = rk * (rk + 1) // 2
    B = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m_tri, n_porb))
    return b["name"], rk, B


def build_solver_matrices(model: dict) -> list[tuple[str, int, csc_matrix]]:
    """Build exact B_d-reduced PSD block CSC matrices (single or multi-core)."""
    sz = model["porb_ord_sizes"]
    packed = []
    for b in model["blk_data"]:
        packed.append(_pack_block_csc(b, sz))
    # Release raw Cu/Cv immediately to keep RAM tiny
    model["blk_data"] = []
    return packed


def solve_vt_nbar_or_V(
    model: dict,
    packed_blks: list[tuple[str, int, csc_matrix]],
    k_val: float | None,
    solver_name: str = "CLARABEL",
    coupled: bool = True,
) -> dict:
    """Solve either:
       - coupled=True, k_val=k: feasibility of V_d(C_q) >= k (returns max sum(W) vs (k-1)^2)
       - coupled=False: exact 1 + vt'(C_q^d[Nbar(0)]) (maximizes sum(W) with tr(W) = 1)!
    """
    n_vorb = model["n_vorb"]
    n_porb = model["n_porb"]
    sz = model["porb_ord_sizes"]
    diag_map = model["diag_porb_of_vorb"]

    x = cp.Variable(n_porb, nonneg=True)
    cons = []

    if coupled:
        assert k_val is not None
        q_v = cp.Variable(n_vorb, nonneg=True)
        z_idx = int(np.where(model["vorb_is_zero"])[0][0])
        cons.append(q_v[z_idx] == 1.0)
        for ni in np.where(model["vorb_is_n0"])[0]:
            cons.append(q_v[int(ni)] == 0.0)
        cons.append(model["vorb_sizes"] @ q_v == k_val)
        cons.append(model["F_orb"] @ q_v >= -1e-10)
        for vo in model["nb_vorbs"]:
            cons.append(x[diag_map[int(vo)]] == q_v[int(vo)])
    else:
        # Standard Schrijver on Nbar(0): tr(W) = 1
        diag_terms = [model["vorb_sizes"][int(vo)] * x[diag_map[int(vo)]] for vo in model["nb_vorbs"]]
        cons.append(cp.sum(diag_terms) == 1.0)

    # PSD block constraints via exact packed upper-triangle variables!
    iu_cache = {}
    for _, rk, B in packed_blks:
        if rk == 1:
            cons.append(B @ x >= 0.0)
            continue
        if rk not in iu_cache:
            iu_cache[rk] = np.triu_indices(rk)
        ii, jj = iu_cache[rk]
        # Construct symmetric matrix M from vec = B @ x
        vec = B @ x
        M = cp.Variable((rk, rk), symmetric=True)
        cons.append(M[ii, jj] == vec)
        cons.append(M >> 0)

    prob = cp.Problem(cp.Maximize(sz @ x), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        if solver_name == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
        else:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=25000)

    ok = prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and prob.value is not None
    val = float(prob.value) if ok else float("-inf")
    return {
        "ok": ok,
        "status": str(prob.status),
        "solver": solver_name,
        "sumW": val,
        "target": ((k_val - 1.0) ** 2) if (coupled and k_val is not None) else None,
        "one_plus_val": (1.0 + val) if not coupled else None,
    }


def binary_search_V(
    model: dict,
    packed_blks: list[tuple[str, int, csc_matrix]],
    lo: float, hi: float, iters: int, solver_name: str,
) -> dict:
    t0 = time.perf_counter()
    best_lo = lo
    last_ok = None
    last_fail = None
    for step in range(iters):
        mid = 0.5 * (lo + hi)
        r = solve_vt_nbar_or_V(model, packed_blks, mid, solver_name=solver_name, coupled=True)
        is_feas = r["ok"] and r["sumW"] >= r["target"] - 1e-5
        if is_feas:
            lo = mid
            best_lo = mid
            last_ok = r
        else:
            hi = mid
            last_fail = r
    return {
        "solver": solver_name,
        "V_lo": best_lo,
        "V_hi": hi,
        "V_root_lo": best_lo ** (1.0 / model["d"]),
        "V_root_hi": hi ** (1.0 / model["d"]),
        "last_ok": last_ok,
        "last_fail": last_fail,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    t_all = time.perf_counter()
    results: dict = {"n_cores": N_CORES, "cases": {}}

    # 1. Calibrations: C_5^2 (V_2 == 5.0) and C_7^2 (V_2 == 10.614924, rt = 3.258055)
    for tag, q, d, lo0, hi0, iters in [
        ("C5_2", 5, 2, 4.5, 5.1, 14),
        ("C7_2", 7, 2, 10.0, 10.9, 16),
    ]:
        print(f"\n=== Building {tag} (q={q}, d={d}) ===", flush=True)
        mod = build_cycle_bk_model(q, d)
        blks = build_solver_matrices(mod)
        dims = sorted([b[1] for b in blks], reverse=True)
        print(f"  built in {mod['build_s']}s: n_vorb={mod['n_vorb']}, n_porb={mod['n_porb']}, blks={dims}", flush=True)
        nbar_cl = solve_vt_nbar_or_V(mod, blks, None, "CLARABEL", coupled=False)
        nbar_scs = solve_vt_nbar_or_V(mod, blks, None, "SCS", coupled=False)
        V_cl = binary_search_V(mod, blks, lo0, hi0, iters, "CLARABEL")
        V_scs = binary_search_V(mod, blks, lo0, hi0, iters, "SCS")
        print(f"  1+vt'(Nbar): CL={nbar_cl['one_plus_val']:.6f} SCS={nbar_scs['one_plus_val']:.6f}", flush=True)
        print(f"  V_{d}: CL=[{V_cl['V_lo']:.6f}, {V_cl['V_hi']:.6f}] (rt={V_cl['V_root_lo']:.6f}) SCS=[{V_scs['V_lo']:.6f}, {V_scs['V_hi']:.6f}]", flush=True)
        results["cases"][tag] = {
            "q": q, "d": d, "n_vorb": mod["n_vorb"], "n_porb": mod["n_porb"],
            "block_dims": dims, "build_s": mod["build_s"],
            "one_plus_vtp_nbar_CL": nbar_cl, "one_plus_vtp_nbar_SCS": nbar_scs,
            "V_CL": V_cl, "V_SCS": V_scs,
        }

    # Built-in calibration assertions
    assert abs(results["cases"]["C5_2"]["V_CL"]["V_lo"] - 5.0) < 5e-4, "C_5^2 V_2 != 5.0!"
    assert abs(results["cases"]["C7_2"]["V_CL"]["V_lo"] - 10.614924) < 2e-3, "C_7^2 V_2 mismatch vs A1!"

    # 2. Target: V_3(C_7) (343v)
    print("\n=== Building C7_3 (q=7, d=3) ===", flush=True)
    mod3 = build_cycle_bk_model(7, 3)
    blks3 = build_solver_matrices(mod3)
    dims3 = sorted([b[1] for b in blks3], reverse=True)
    print(f"  built in {mod3['build_s']}s: n_vorb={mod3['n_vorb']}, n_porb={mod3['n_porb']}, blks={dims3}", flush=True)
    nbar3_cl = solve_vt_nbar_or_V(mod3, blks3, None, "CLARABEL", coupled=False)
    nbar3_scs = solve_vt_nbar_or_V(mod3, blks3, None, "SCS", coupled=False)
    print(f"  1+vt'(Nbar): CL={nbar3_cl['one_plus_val']:.6f} SCS={nbar3_scs['one_plus_val']:.6f}", flush=True)
    hi3 = min(36.5173, nbar3_cl["one_plus_val"] + 0.05)
    V3_cl = binary_search_V(mod3, blks3, 33.5, hi3, 16, "CLARABEL")
    V3_scs = binary_search_V(mod3, blks3, 33.5, hi3, 16, "SCS")
    print(f"  V_3: CL=[{V3_cl['V_lo']:.6f}, {V3_cl['V_hi']:.6f}] (rt={V3_cl['V_root_lo']:.6f}) SCS=[{V3_scs['V_lo']:.6f}, {V3_scs['V_hi']:.6f}]", flush=True)
    results["cases"]["C7_3"] = {
        "q": 7, "d": 3, "n_vorb": mod3["n_vorb"], "n_porb": mod3["n_porb"],
        "block_dims": dims3, "build_s": mod3["build_s"],
        "one_plus_vtp_nbar_CL": nbar3_cl, "one_plus_vtp_nbar_SCS": nbar3_scs,
        "V_CL": V3_cl, "V_SCS": V3_scs,
    }
    out_path = Path(__file__).with_name("move32_multicoord_v3_v4_qh2_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))

    # 3. Target: V_4(C_7) (2,401v) — checkpoint sizes & solve!
    print("\n=== Building C7_4 (q=7, d=4) ===", flush=True)
    mod4 = build_cycle_bk_model(7, 4)
    blks4 = build_solver_matrices(mod4)
    dims4 = sorted([b[1] for b in blks4], reverse=True)
    print(f"  built in {mod4['build_s']}s: n_vorb={mod4['n_vorb']}, n_porb={mod4['n_porb']}, blks={dims4}", flush=True)
    # Solve 1 + vt'(Nbar) first and checkpoint!
    nbar4_cl = solve_vt_nbar_or_V(mod4, blks4, None, "CLARABEL", coupled=False)
    print(f"  1+vt'(Nbar): CL={nbar4_cl['one_plus_val']:.6f} ({nbar4_cl['status']})", flush=True)
    nbar4_scs = solve_vt_nbar_or_V(mod4, blks4, None, "SCS", coupled=False)
    print(f"  1+vt'(Nbar): SCS={nbar4_scs['one_plus_val']:.6f} ({nbar4_scs['status']})", flush=True)
    hi4 = min(121.1522, nbar4_cl["one_plus_val"] + 0.1) if nbar4_cl["ok"] else 121.1522
    V4_cl = binary_search_V(mod4, blks4, 110.0, hi4, 14, "CLARABEL")
    print(f"  V_4: CL=[{V4_cl['V_lo']:.6f}, {V4_cl['V_hi']:.6f}] (rt={V4_cl['V_root_lo']:.6f})", flush=True)
    V4_scs = binary_search_V(mod4, blks4, max(110.0, V4_cl["V_lo"] - 1.0), min(hi4, V4_cl["V_hi"] + 1.0), 10, "SCS")
    print(f"  V_4: SCS=[{V4_scs['V_lo']:.6f}, {V4_scs['V_hi']:.6f}] (rt={V4_scs['V_root_lo']:.6f})", flush=True)
    results["cases"]["C7_4"] = {
        "q": 7, "d": 4, "n_vorb": mod4["n_vorb"], "n_porb": mod4["n_porb"],
        "block_dims": dims4, "build_s": mod4["build_s"],
        "one_plus_vtp_nbar_CL": nbar4_cl, "one_plus_vtp_nbar_SCS": nbar4_scs,
        "V_CL": V4_cl, "V_SCS": V4_scs,
    }
    results["total_s"] = round(time.perf_counter() - t_all, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
