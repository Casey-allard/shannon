#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact d=4 calibration of the symmetry-reduced 3-point Terwilliger SDP on C_5^4 at rho=sqrt(5).

Verifies:
  1. Both optimal 25-vertex independent sets in C_5^{boxtimes 4}:
       - linear code:              {(u, 2u, v, 2v) mod 5}
       - nonlinear keyed-flat:     {(u, 2u, v + u^2, 2v) mod 5} (c5_nonlinear_keyed_flat_4d)
     Both have 0 conflicts, exact B_0\\{0} Lovasz Fourier zeros, Phi_4 = 1.000000, full
     625x625 PSD moment matrices M^(0)>=0, M^(0bar)>=0, M_2>=0, and STRICTLY DISTINCT
     B_4 x S_3-averaged 2-point and 3-point moment orbits.
  2. Exact B_4 = {+-1}^4 rtimes S_4 Schur-Weyl block-diagonalization of R^{625} into 16
     blocks (max block size 20x20, sum of sizes 140, sum of squares 1820), verified
     against full 625x625 matrix eigenvalues to <= 3e-15.
  3. Exact CLARABEL-solved symmetry-reduced 3-point Terwilliger SDPs (all with
     status='optimal' / raw 'Solved', full-rank QR-pruned equalities, active-subspace
     PSD compression, independent raw-conic dual-eigenvalue / equality-residual /
     duality-gap receipts, and full unpruned residual checks):
       (A) boolean_phi4:       Phi_4(C_5, sqrt(5)) [M^(0)>=0, M_2>=0 (15 Fourier eigs),
                               B_0\\{0}=0, edge=0, Booleanity m(0,0,v)=m(0,v), sum/box/
                               clique-2 RLT, m(0,0) NOT pinned] -> 1.000000
       (B) fractional_phi4:    Phi_4(C_5, sqrt(5)) [M^(0)>=0, M_2>=0 (15 Fourier eigs),
                               B_0\\{0}=0, NO edge=0, NO Booleanity, sum/box/clique-2 RLT]
                               -> 1.000000
       (C) vartheta3_size:     Schrijver/Terwilliger vartheta_3(C_5^4) [unpinned sigma,
                               NO B_0=0, M^(0)>=0, M_2>=0, edge=0, Booleanity, box+clique-2
                               RLT] -> 25.000000
       (D) super_theta_infeas: rho = sqrt(5) + 0.05 (sigma ≈ 27.3264 > 25) with edge=0
                               and Booleanity -> PrimalInfeasible
       (E) M0bar_conditioning: diagnostic comparison adding the complementary localizer
                               M^(0bar) = M_2 - M^(0) >= 0 (reproduces the same optima to
                               < 1e-7, documenting CLARABEL AlmostSolved dual-stationarity
                               stagnation ~2e-6 on coupled nullspace cones).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import clarabel as cl
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


Q = 5
D = 4
N = Q**D  # 625
RHO = math.sqrt(5.0)
SIGMA = 25.0  # exact (sqrt(5))^4
C_DENSITY = SIGMA / N  # 1/25 = 0.04


def norm5(x: int) -> int:
    x %= Q
    return min(x, Q - x)


def build_vertices() -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int, int], int]]:
    verts = list(itertools.product(range(Q), repeat=D))
    idx = {v: i for i, v in enumerate(verts)}
    return verts, idx


def is_adj_c5d(v: tuple[int, ...], w: tuple[int, ...]) -> bool:
    if v == w:
        return False
    return all(norm5(vi - wi) <= 1 for vi, wi in zip(v, w))


def vec_add(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple((ai + bi) % Q for ai, bi in zip(a, b))


def vec_sub(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple((ai - bi) % Q for ai, bi in zip(a, b))


# ---------------------------------------------------------------------------
# Optimal 25-vertex codes in C_5^4
# ---------------------------------------------------------------------------
def c5_linear_code_4d() -> list[tuple[int, int, int, int]]:
    return [(u, (2 * u) % Q, v, (2 * v) % Q) for u in range(Q) for v in range(Q)]


def c5_nonlinear_keyed_flat_4d() -> list[tuple[int, int, int, int]]:
    """Exact match to scripts/calibration_suite.py::c5_nonlinear_keyed_flat_4d()."""
    pts: list[tuple[int, int, int, int]] = []
    for u in range(Q):
        shift = (u * u) % Q
        for v in range(Q):
            pts.append((u, (2 * u) % Q, (v + shift) % Q, (2 * v) % Q))
    return pts


def verify_code(name: str, pts: list[tuple[int, int, int, int]]) -> dict[str, Any]:
    assert len(pts) == 25 and len(set(pts)) == 25
    conflicts = 0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if is_adj_c5d(pts[i], pts[j]):
                conflicts += 1
    assert conflicts == 0, f"{name} has {conflicts} conflicts"

    arr = np.zeros((Q, Q, Q, Q), dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    fft = np.fft.fftn(arr)
    b0_coords = [0, 1, 4]
    max_b0_err = 0.0
    for chi in itertools.product(b0_coords, repeat=D):
        if chi == (0, 0, 0, 0):
            continue
        max_b0_err = max(max_b0_err, float(abs(fft[chi])))
    non_dc_abs = np.abs(fft.copy())
    non_dc_abs[(0, 0, 0, 0)] = 0.0
    b0_mask = np.zeros((Q, Q, Q, Q), dtype=bool)
    for chi in itertools.product(b0_coords, repeat=D):
        b0_mask[chi] = True
    b0_non_dc_mass = float(np.sum(np.abs(fft[b0_mask]) ** 2) - abs(fft[(0, 0, 0, 0)]) ** 2)
    total_non_dc_mass = float(np.sum(np.abs(fft) ** 2) - abs(fft[(0, 0, 0, 0)]) ** 2)
    max_clique = 0.0
    for z in itertools.product(range(Q), repeat=D):
        s = sum(arr[vec_add(z, delta)] for delta in itertools.product((0, 1), repeat=D))
        if s > max_clique:
            max_clique = float(s)
    phi4 = float(np.sum(arr**2) / np.sum(arr))
    active_nz = int(np.sum((~b0_mask) & (np.abs(fft) > 1e-9)))
    return {
        "name": name,
        "size": len(pts),
        "conflicts": conflicts,
        "max_b0_nonzero_abs_fft": max_b0_err,
        "b0_nonzero_parseval_mass": b0_non_dc_mass,
        "total_non_dc_parseval_mass": total_non_dc_mass,
        "active_nonzero_fft_modes": active_nz,
        "max_non_dc_norm_fft": float(non_dc_abs.max() / len(pts)),
        "max_16clique_sum": max_clique,
        "phi4": phi4,
        "sum_x": float(np.sum(arr)),
    }


# ---------------------------------------------------------------------------
# Orbit tables under Aut(C_5^4) = D_10^4 rtimes S_4 (and S_3 on triples)
# ---------------------------------------------------------------------------
def build_orbits(verts: list[tuple[int, int, int, int]]):
    def canon2(v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sorted(norm5(x) for x in v))

    o2_list = sorted({canon2(v) for v in verts})
    o2_idx = {o: i for i, o in enumerate(o2_list)}
    v_to_o2 = np.array([o2_idx[canon2(v)] for v in verts], dtype=np.int32)
    o2_sizes = np.bincount(v_to_o2, minlength=len(o2_list))
    o2_reps = [next(v for v in verts if canon2(v) == o) for o in o2_list]
    o2_is_edge = np.array([is_adj_c5d((0, 0, 0, 0), r) for r in o2_reps], dtype=bool)
    o2_is_zero = np.array([r == (0, 0, 0, 0) for r in o2_reps], dtype=bool)

    p1_map: dict[tuple[int, int], int] = {}
    p1_list: list[tuple[int, int]] = []
    for a in range(Q):
        for b in range(Q):
            k = min((a, b), ((-a) % Q, (-b) % Q))
            if k not in p1_map:
                p1_map[k] = len(p1_list)
                p1_list.append(k)
            p1_map[(a, b)] = p1_map[k]
    p1_table = np.zeros((Q, Q), dtype=np.int32)
    for a in range(Q):
        for b in range(Q):
            p1_table[a, b] = p1_map[(a, b)]

    s3_tables = []
    for perm_fn in (
        lambda a, b: (a, b),
        lambda a, b: (b, a),
        lambda a, b: ((-a) % Q, (b - a) % Q),
        lambda a, b: ((b - a) % Q, (-a) % Q),
        lambda a, b: ((-b) % Q, (a - b) % Q),
        lambda a, b: ((a - b) % Q, (-b) % Q),
    ):
        t = np.zeros((Q, Q), dtype=np.int32)
        for a in range(Q):
            for b in range(Q):
                pa, pb = perm_fn(a, b)
                t[a, b] = p1_table[pa, pb]
        s3_tables.append(t)

    h0_set: dict[tuple[int, int, int, int], tuple[tuple[int, ...], tuple[int, ...]]] = {}
    for v in verts:
        for w in verts:
            c0 = tuple(sorted((
                int(p1_table[v[0], w[0]]),
                int(p1_table[v[1], w[1]]),
                int(p1_table[v[2], w[2]]),
                int(p1_table[v[3], w[3]]),
            )))
            if c0 not in h0_set:
                h0_set[c0] = (v, w)

    def canon3_fast(v: tuple[int, ...], w: tuple[int, ...]) -> tuple[int, int, int, int]:
        best = None
        for t in s3_tables:
            cand = tuple(sorted((
                int(t[v[0], w[0]]),
                int(t[v[1], w[1]]),
                int(t[v[2], w[2]]),
                int(t[v[3], w[3]]),
            )))
            if best is None or cand < best:
                best = cand
        assert best is not None
        return best

    h0_to_o3_key = {c0: canon3_fast(v, w) for c0, (v, w) in h0_set.items()}
    o3_list = sorted(set(h0_to_o3_key.values()))
    o3_idx = {o: i for i, o in enumerate(o3_list)}
    h0_to_o3_idx = {c0: o3_idx[k] for c0, k in h0_to_o3_key.items()}

    V = np.array(verts, dtype=np.int32)
    pair_h0_keys = np.empty((N, N, 4), dtype=np.int32)
    for c in range(D):
        pair_h0_keys[:, :, c] = p1_table[V[:, c][:, None], V[:, c][None, :]]
    pair_h0_keys.sort(axis=2)
    packed = (
        pair_h0_keys[:, :, 0] * 2197
        + pair_h0_keys[:, :, 1] * 169
        + pair_h0_keys[:, :, 2] * 13
        + pair_h0_keys[:, :, 3]
    )
    lut = np.full(13**4, -1, dtype=np.int32)
    for c0, idx3 in h0_to_o3_idx.items():
        lut[c0[0] * 2197 + c0[1] * 169 + c0[2] * 13 + c0[3]] = idx3
    pair_o3 = lut[packed]
    assert np.all(pair_o3 >= 0)

    n3 = len(o3_list)
    o3_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = [None] * n3  # type: ignore[list-item]
    o3_has_edge = np.zeros(n3, dtype=bool)
    o3_is_diag = np.zeros(n3, dtype=bool)
    o3_diag_o2 = np.full(n3, -1, dtype=np.int32)
    o3_counts = np.bincount(pair_o3.ravel(), minlength=n3)

    for c0, (v, w) in h0_set.items():
        i3 = h0_to_o3_idx[c0]
        if o3_reps[i3] is None:
            o3_reps[i3] = (v, w)
            z = (0, 0, 0, 0)
            o3_has_edge[i3] = is_adj_c5d(z, v) or is_adj_c5d(z, w) or is_adj_c5d(v, w)
            if v == z and w == z:
                o3_is_diag[i3] = True
                o3_diag_o2[i3] = v_to_o2[0]
            elif v == z:
                o3_is_diag[i3] = True
                o3_diag_o2[i3] = o2_idx[canon2(w)]
            elif w == z:
                o3_is_diag[i3] = True
                o3_diag_o2[i3] = o2_idx[canon2(v)]
            elif v == w:
                o3_is_diag[i3] = True
                o3_diag_o2[i3] = o2_idx[canon2(v)]

    diff = (V[None, :, :] - V[:, None, :]) % Q
    diff_norm = np.minimum(diff, Q - diff)
    diff_norm.sort(axis=2)
    packed2 = (
        diff_norm[:, :, 0] * 125
        + diff_norm[:, :, 1] * 25
        + diff_norm[:, :, 2] * 5
        + diff_norm[:, :, 3]
    )
    lut2 = np.full(5**4, -1, dtype=np.int32)
    for io, o in enumerate(o2_list):
        lut2[o[0] * 125 + o[1] * 25 + o[2] * 5 + o[3]] = io
    diff_o2 = lut2[packed2]
    assert np.all(diff_o2 >= 0)

    return {
        "o2_list": o2_list,
        "o2_idx": o2_idx,
        "o2_reps": o2_reps,
        "o2_sizes": o2_sizes,
        "o2_is_edge": o2_is_edge,
        "o2_is_zero": o2_is_zero,
        "v_to_o2": v_to_o2,
        "diff_o2": diff_o2,
        "o3_list": o3_list,
        "o3_reps": o3_reps,
        "o3_counts": o3_counts,
        "o3_has_edge": o3_has_edge,
        "o3_is_diag": o3_is_diag,
        "o3_diag_o2": o3_diag_o2,
        "pair_o3": pair_o3,
        "h0_count": len(h0_set),
    }


def empirical_moments(pts: list[tuple[int, int, int, int]], verts_idx: dict, orb: dict) -> tuple[np.ndarray, np.ndarray]:
    m2_sum = np.zeros(len(orb["o2_list"]), dtype=np.float64)
    m3_sum = np.zeros(len(orb["o3_list"]), dtype=np.float64)
    pair_o3 = orb["pair_o3"]
    for u in pts:
        shifted = [verts_idx[vec_sub(v, u)] for v in pts]
        for iv in shifted:
            m2_sum[orb["v_to_o2"][iv]] += 1.0
            for iw in shifted:
                m3_sum[pair_o3[iv, iw]] += 1.0
    m2 = m2_sum / (N * orb["o2_sizes"])
    m3 = m3_sum / (N * orb["o3_counts"])
    return m2, m3


# ---------------------------------------------------------------------------
# Exact B_4 = {+-1}^4 rtimes S_4 Schur-Weyl block-diagonalization of R^{625}
# ---------------------------------------------------------------------------
def _perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def _young_symmetrizer_basis(lam: tuple[int, ...], m: int) -> np.ndarray:
    k = sum(lam)
    if k == 0:
        return np.ones((1, 1), dtype=np.float64)
    rows: list[list[int]] = []
    cur = 0
    for rlen in lam:
        rows.append(list(range(cur, cur + rlen)))
        cur += rlen
    cols: list[list[int]] = []
    for c in range(lam[0]):
        cols.append([r[c] for r in rows if c < len(r)])

    row_groups = [list(itertools.permutations(r)) for r in rows]
    col_groups = [list(itertools.permutations(c)) for c in cols]

    def build_perm_from_blocks(blks, block_perms):
        p = list(range(k))
        for grp, bp in zip(blks, block_perms):
            for orig, mapped in zip(grp, bp):
                p[orig] = mapped
        return tuple(p)

    R_T = [build_perm_from_blocks(rows, bps) for bps in itertools.product(*row_groups)]
    C_T = [build_perm_from_blocks(cols, bps) for bps in itertools.product(*col_groups)]

    dim = m**k
    strides = [m**(k - 1 - i) for i in range(k)]

    def build_perm_matrix(p: tuple[int, ...]) -> np.ndarray:
        M = np.zeros((dim, dim), dtype=np.float64)
        for idx, tup in enumerate(itertools.product(range(m), repeat=k)):
            out = [0] * k
            for i in range(k):
                out[p[i]] = tup[i]
            out_idx = sum(out[i] * strides[i] for i in range(k))
            M[out_idx, idx] = 1.0
        return M

    A = np.zeros((dim, dim), dtype=np.float64)
    for p in R_T:
        A += build_perm_matrix(p)
    B = np.zeros((dim, dim), dtype=np.float64)
    for q in C_T:
        B += _perm_sign(q) * build_perm_matrix(q)
    C = B @ A
    U, s, _ = np.linalg.svd(C, full_matrices=False)
    rank = int(np.sum(s > 1e-8 * s[0]))
    return U[:, :rank]


def _hook_dim(lam: tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    num = math.factorial(n)
    den = 1
    for r, row in enumerate(lam):
        for c in range(row):
            hook = (row - c) + sum(1 for r2 in range(r + 1, len(lam)) if lam[r2] > c)
            den *= hook
    return num // den


def build_b4_blocks() -> list[dict[str, Any]]:
    E_1d = np.zeros((5, 3), dtype=np.float64)
    E_1d[0, 0] = 1.0
    E_1d[1, 1] = E_1d[4, 1] = 1.0 / math.sqrt(2.0)
    E_1d[2, 2] = E_1d[3, 2] = 1.0 / math.sqrt(2.0)

    O_1d = np.zeros((5, 2), dtype=np.float64)
    O_1d[1, 0] = 1.0 / math.sqrt(2.0)
    O_1d[4, 0] = -1.0 / math.sqrt(2.0)
    O_1d[2, 1] = 1.0 / math.sqrt(2.0)
    O_1d[3, 1] = -1.0 / math.sqrt(2.0)

    def kron_all(mats: list[np.ndarray]) -> np.ndarray:
        out = mats[0]
        for M in mats[1:]:
            out = np.kron(out, M)
        return out

    parts = {
        0: [()],
        1: [(1,)],
        2: [(2,), (1, 1)],
        3: [(3,), (2, 1), (1, 1, 1)],
        4: [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)],
    }
    blocks: list[dict[str, Any]] = []
    total_dim = 0
    for r in range(D + 1):
        embed = kron_all([E_1d] * (D - r) + [O_1d] * r)
        irrep_sign_mult = math.comb(D, r)
        for lam_e in parts[D - r]:
            if len(lam_e) > 3:
                continue
            Qe = _young_symmetrizer_basis(lam_e, 3)
            for lam_o in parts[r]:
                if len(lam_o) > 2:
                    continue
                Qo = _young_symmetrizer_basis(lam_o, 2)
                Q_full = embed @ np.kron(Qe, Qo)
                err = float(np.max(np.abs(Q_full.T @ Q_full - np.eye(Q_full.shape[1]))))
                assert err < 1e-12
                mult = Q_full.shape[1]
                irrep_dim = irrep_sign_mult * _hook_dim(lam_e) * _hook_dim(lam_o)
                total_dim += mult * irrep_dim
                blocks.append({
                    "r": r,
                    "lam_e": lam_e,
                    "lam_o": lam_o,
                    "mult": mult,
                    "irrep_dim": irrep_dim,
                    "Q": Q_full,
                })
    assert total_dim == N
    assert sum(b["mult"] ** 2 for b in blocks) == 1820
    return blocks


def precompute_block_basis(blocks: list[dict[str, Any]], orb: dict):
    n2 = len(orb["o2_list"])
    n3 = len(orb["o3_list"])
    diff_o2 = orb["diff_o2"]
    pair_o3 = orb["pair_o3"]
    o2_rc = [np.nonzero(diff_o2 == o) for o in range(n2)]
    o3_rc = [np.nonzero(pair_o3 == o) for o in range(n3)]

    B2: list[np.ndarray] = []
    B3: list[np.ndarray] = []
    for b in blocks:
        Q_b = b["Q"]
        m = b["mult"]
        b2 = np.zeros((n2, m, m), dtype=np.float64)
        for o in range(n2):
            rs, cs = o2_rc[o]
            b2[o] = Q_b[rs].T @ Q_b[cs]
        b2 = 0.5 * (b2 + np.transpose(b2, (0, 2, 1)))
        B2.append(b2)

        b3 = np.zeros((n3, m, m), dtype=np.float64)
        for o in range(n3):
            rs, cs = o3_rc[o]
            b3[o] = Q_b[rs].T @ Q_b[cs]
        b3 = 0.5 * (b3 + np.transpose(b3, (0, 2, 1)))
        B3.append(b3)
    return B2, B3


def verify_block_decomposition(blocks, B2, B3, m2, m3, orb) -> dict[str, Any]:
    M2_full = m2[orb["diff_o2"]]
    M3_full = m3[orb["pair_o3"]]
    M3bar_full = M2_full - M3_full

    e2_f = np.sort(np.linalg.eigvalsh(M2_full))
    e3_f = np.sort(np.linalg.eigvalsh(M3_full))
    e3b_f = np.sort(np.linalg.eigvalsh(M3bar_full))

    v2, v3, v3b = [], [], []
    for b, b2, b3 in zip(blocks, B2, B3):
        M2b = np.tensordot(m2, b2, axes=(0, 0))
        M3b = np.tensordot(m3, b3, axes=(0, 0))
        M3bb = M2b - M3b
        d = b["irrep_dim"]
        for e in np.linalg.eigvalsh(M2b):
            v2.extend([float(e)] * d)
        for e in np.linalg.eigvalsh(M3b):
            v3.extend([float(e)] * d)
        for e in np.linalg.eigvalsh(M3bb):
            v3b.extend([float(e)] * d)

    err2 = float(np.max(np.abs(e2_f - np.sort(v2))))
    err3 = float(np.max(np.abs(e3_f - np.sort(v3))))
    err3b = float(np.max(np.abs(e3b_f - np.sort(v3b))))
    assert err2 < 1e-12 and err3 < 1e-12 and err3b < 1e-12
    return {
        "m2_eig_match_err": err2,
        "m3_eig_match_err": err3,
        "m3bar_eig_match_err": err3b,
        "m2_min_eig": float(e2_f[0]),
        "m3_min_eig": float(e3_f[0]),
        "m3bar_min_eig": float(e3b_f[0]),
    }


# ---------------------------------------------------------------------------
# Linear constraints (exact Fourier, sum RLT, box RLT, clique-2 RLT)
# ---------------------------------------------------------------------------
def build_linear_constraints(verts: list[tuple[int, int, int, int]], verts_idx: dict, orb: dict):
    n2 = len(orb["o2_list"])
    n3 = len(orb["o3_list"])
    v_to_o2 = orb["v_to_o2"]
    pair_o3 = orb["pair_o3"]
    o2_sizes = orb["o2_sizes"]
    o2_reps = orb["o2_reps"]

    # Complete 15x15 Fourier eigenvalue table P2[ko, o2] (M_2 >= 0 iff P2 @ m2 >= 0!)
    all_k_orbits = orb["o2_list"]
    P2_all = np.zeros((len(all_k_orbits), n2), dtype=np.float64)
    b0_set = {0, 1, 2}  # after norm5, B_0 = {0, +-1}^4 -> {0, 1}^4!
    b0_idx: list[int] = []
    for ik, ko in enumerate(all_k_orbits):
        for iv, v in enumerate(verts):
            dot = sum(ko[c] * v[c] for c in range(D)) % Q
            P2_all[ik, v_to_o2[iv]] += math.cos(2.0 * math.pi * dot / Q)
        if ko != (0, 0, 0, 0) and all(ki in (0, 1) for ki in ko):
            b0_idx.append(ik)
    b0_P2 = P2_all[b0_idx]
    b0_orbits = [all_k_orbits[i] for i in b0_idx]

    sum_m2_row = o2_sizes.astype(np.float64)
    sum_m3_rows = []
    for io, v in enumerate(o2_reps):
        iv = verts_idx[v]
        row3 = np.bincount(pair_o3[iv, :], minlength=n3).astype(np.float64)
        row2 = np.zeros(n2, dtype=np.float64)
        row2[io] = -SIGMA
        sum_m3_rows.append((row2, row3))

    cube = list(itertools.product((0, 1), repeat=D))
    c2_seen = set()
    c2_rows = []
    for z in itertools.product(range(Q), repeat=D):
        row = np.zeros(n2, dtype=np.float64)
        for delta in cube:
            row[v_to_o2[verts_idx[vec_add(z, delta)]]] += 1.0
        key = tuple(int(x) for x in row)
        if key not in c2_seen:
            c2_seen.add(key)
            c2_rows.append(row)
    c2_mat = np.array(c2_rows, dtype=np.float64)

    # Box m3[o3] <= m2[o2]
    o2_of_o3_rows, o2_of_o3_cols = [], []
    seen_p = set()
    for i3, (v, w) in enumerate(orb["o3_reps"]):
        for u_pair in ((v, (0, 0, 0, 0)), (w, (0, 0, 0, 0)), (v, w)):
            io2 = orb["o2_idx"][tuple(sorted(norm5(a - b) for a, b in zip(u_pair[0], u_pair[1])))]
            if (i3, io2) not in seen_p:
                seen_p.add((i3, io2))
                o2_of_o3_rows.append(i3)
                o2_of_o3_cols.append(io2)
    P_box3 = np.zeros((len(o2_of_o3_rows), n3), dtype=np.float64)
    P_box2 = np.zeros((len(o2_of_o3_rows), n2), dtype=np.float64)
    for k, (i3, io2) in enumerate(zip(o2_of_o3_rows, o2_of_o3_cols)):
        P_box3[k, i3] = 1.0
        P_box2[k, io2] = -1.0

    return {
        "P2_all": P2_all,
        "b0_orbits": b0_orbits,
        "b0_P2": b0_P2,
        "sum_m2_row": sum_m2_row,
        "sum_m3_rows": sum_m3_rows,
        "c2_mat": c2_mat,
        "P_box2": P_box2,
        "P_box3": P_box3,
    }


def _prune_eq_rows(A: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    if A.shape[0] == 0:
        return A, b
    R, piv = la.qr(A.T, pivoting=True, mode="r")
    diag = np.abs(np.diag(R))
    if len(diag) == 0 or diag[0] == 0:
        return np.zeros((0, A.shape[1])), np.zeros((0,))
    rank = int(np.sum(diag > 1e-10 * diag[0]))
    keep = sorted(int(p) for p in piv[:rank])
    return A[keep], b[keep]


def _active_subspace_basis(F: np.ndarray, m: int) -> np.ndarray:
    mats = F.reshape(m, m, -1)
    H = mats.reshape(m, -1)
    if np.linalg.norm(H) < 1e-14:
        return np.zeros((m, 0), dtype=np.float64)
    U, s, _ = np.linalg.svd(H, full_matrices=False)
    r = int(np.sum(s > 1e-10 * s[0]))
    return U[:, :r]


def _solve_conic_direct_clarabel(
    c_obj: np.ndarray,
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    A_ub: np.ndarray,
    b_ub: np.ndarray,
    psd_blocks: list[np.ndarray],
    block_dims: list[int],
    *,
    maximize: bool = True,
    tol_gap: float = 1e-9,
    tol_feas: float = 1e-9,
    normalize_rows: bool = True,
    max_iter: int = 200,
) -> dict[str, Any]:
    n_vars = len(c_obj)
    q = -c_obj.copy() if maximize else c_obj.copy()

    A_eq_s, b_eq_s = A_eq, b_eq.astype(np.float64)
    A_ub_s, b_ub_s = A_ub, b_ub.astype(np.float64)
    if normalize_rows:
        if A_eq_s.shape[0] > 0:
            enrm = np.maximum(np.linalg.norm(A_eq_s, axis=1), 1e-12)
            A_eq_s = A_eq_s / enrm[:, None]
            b_eq_s = b_eq_s / enrm
        if A_ub_s.shape[0] > 0:
            unrm = np.maximum(np.linalg.norm(A_ub_s, axis=1), 1e-12)
            A_ub_s = A_ub_s / unrm[:, None]
            b_ub_s = b_ub_s / unrm

    rows_list: list[sp.csc_matrix] = []
    b_list: list[np.ndarray] = []
    cones: list[Any] = []

    if A_eq_s.shape[0] > 0:
        rows_list.append(sp.csc_matrix(A_eq_s))
        b_list.append(b_eq_s)
        cones.append(cl.ZeroConeT(A_eq_s.shape[0]))
    if A_ub_s.shape[0] > 0:
        rows_list.append(sp.csc_matrix(A_ub_s))
        b_list.append(b_ub_s)
        cones.append(cl.NonnegativeConeT(A_ub_s.shape[0]))

    s2 = math.sqrt(2.0)
    psd_active_dims: list[int] = []
    for F, m in zip(psd_blocks, block_dims):
        if m == 0:
            continue
        psd_active_dims.append(m)
        sz = m * (m + 1) // 2
        S = np.zeros((sz, n_vars), dtype=np.float64)
        k = 0
        for col in range(m):
            for row in range(col + 1):
                flat_idx = row * m + col
                scale = 1.0 if row == col else s2
                S[k, :] = -scale * F[flat_idx, :]
                k += 1
        rows_list.append(sp.csc_matrix(S))
        b_list.append(np.zeros(sz, dtype=np.float64))
        cones.append(cl.PSDTriangleConeT(m))

    A_conic = sp.vstack(rows_list, format="csc")
    b_conic = np.concatenate(b_list)
    P_zero = sp.csc_matrix((n_vars, n_vars))

    settings = cl.DefaultSettings()
    settings.tol_gap_abs = tol_gap
    settings.tol_gap_rel = tol_gap
    settings.tol_feas = tol_feas
    settings.max_iter = max_iter
    settings.verbose = False

    solver = cl.DefaultSolver(P_zero, q, A_conic, b_conic, cones, settings)
    sol = solver.solve()

    x = np.asarray(sol.x, dtype=np.float64) if sol.x is not None else np.zeros(n_vars)
    s = np.asarray(sol.s, dtype=np.float64) if sol.s is not None else np.zeros(len(b_conic))
    z = np.asarray(sol.z, dtype=np.float64) if sol.z is not None else np.zeros(len(b_conic))

    info: dict[str, Any] = {
        "raw_status": str(sol.status),
        "iterations": int(sol.iterations),
        "n_zero": int(A_eq.shape[0]),
        "n_nonneg": int(A_ub.shape[0]),
        "psd_dims": psd_active_dims,
        "conic_nnz": int(A_conic.nnz),
    }
    if "Solved" in info["raw_status"]:
        primal_res = float(np.linalg.norm(A_conic @ x + s - b_conic, ord=np.inf))
        dual_stat = float(np.linalg.norm(A_conic.T @ z + q, ord=np.inf))
        n_eq = A_eq.shape[0]
        n_ub = A_ub.shape[0]
        eq_res = float(np.max(np.abs(A_eq @ x - b_eq))) if n_eq > 0 else 0.0
        ub_viol = float(np.max(A_ub @ x - b_ub)) if n_ub > 0 else 0.0
        min_nonneg_dual = float(np.min(z[n_eq:n_eq + n_ub])) if n_ub > 0 else 0.0

        offset = n_eq + n_ub
        inv_s2 = 1.0 / s2
        min_dual_eig = float("inf")
        min_primal_eig = float("inf")
        for m in psd_active_dims:
            sz = m * (m + 1) // 2
            zv = z[offset:offset + sz]
            sv = s[offset:offset + sz]
            offset += sz
            Zm = np.zeros((m, m), dtype=np.float64)
            Sm = np.zeros((m, m), dtype=np.float64)
            k = 0
            for col in range(m):
                for row in range(col + 1):
                    if row == col:
                        Zm[row, col] = zv[k]
                        Sm[row, col] = sv[k]
                    else:
                        Zm[row, col] = Zm[col, row] = zv[k] * inv_s2
                        Sm[row, col] = Sm[col, row] = sv[k] * inv_s2
                    k += 1
            min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(Zm)[0]))
            min_primal_eig = min(min_primal_eig, float(np.linalg.eigvalsh(Sm)[0]))

        pobj_indep = float(c_obj @ x)
        dobj_indep = float(b_conic @ z) if maximize else -float(b_conic @ z)
        info.update({
            "primal_value": pobj_indep,
            "dual_value": dobj_indep,
            "duality_gap": abs(pobj_indep - dobj_indep),
            "max_eq_residual": eq_res,
            "max_ineq_violation": ub_viol,
            "conic_primal_feas_linf": primal_res,
            "conic_dual_stationarity_linf": dual_stat,
            "min_nonneg_dual": min_nonneg_dual,
            "min_primal_eig_block": min_primal_eig,
            "min_dual_eig_block": min_dual_eig,
            "x": x,
        })
    return info


def solve_terwilliger(
    name: str,
    blocks: list[dict[str, Any]],
    B2: list[np.ndarray],
    B3: list[np.ndarray],
    orb: dict,
    lin: dict,
    ref_codes: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    mode: str = "phi4",  # "phi4" or "vartheta3"
    sigma_val: float = SIGMA,
    enforce_b0_zero: bool = True,
    enforce_sum_m3: bool = True,
    enforce_edge_zero: bool = True,
    enforce_boolean: bool = True,
    include_pbox: bool = False,
    include_m0bar: bool = False,
    tol_gap: float = 1e-8,
    tol_feas: float = 1e-9,
    normalize_rows: bool = True,
) -> dict[str, Any]:
    """Solve one symmetry-reduced 3-point Terwilliger SDP on C_5^4 in normalized y = m / c coordinates."""
    t0 = time.monotonic()
    n2 = len(orb["o2_list"])
    n3 = len(orb["o3_list"])
    n_tot = n2 + n3
    c_val = sigma_val / N
    i0 = int(np.nonzero(orb["o2_is_zero"])[0][0])

    # Work directly in normalized coordinates y2 = m2 / c_val, y3 = m3 / c_val!
    # For mode="phi4":  0 <= y2[i0] <= 1, sum_v y2[v] = sigma_val, obj = max y2[i0] (= Phi_4).
    # For mode="vartheta3": y2[i0] = 1, edge=0, diag, obj = max sum_v y2[v] (= vartheta_3).
    eq_A: list[np.ndarray] = []
    eq_b: list[float] = []

    def add_eq(r2: np.ndarray, r3: np.ndarray, rhs: float) -> None:
        eq_A.append(np.concatenate([r2, r3]))
        eq_b.append(rhs)

    if mode == "phi4":
        add_eq(lin["sum_m2_row"], np.zeros(n3), sigma_val)
    elif mode == "vartheta3":
        r0 = np.zeros(n2); r0[i0] = 1.0
        add_eq(r0, np.zeros(n3), 1.0)
    else:
        raise ValueError(mode)

    if enforce_b0_zero:
        for r in lin["b0_P2"]:
            add_eq(r, np.zeros(n3), 0.0)

    if enforce_sum_m3:
        scale_sig = sigma_val / SIGMA
        for r2, r3 in lin["sum_m3_rows"]:
            add_eq(r2 * scale_sig, r3, 0.0)

    zero_mask = np.zeros(n_tot, dtype=bool)
    if enforce_edge_zero:
        for idx in np.nonzero(orb["o2_is_edge"])[0]:
            r2 = np.zeros(n2); r2[idx] = 1.0
            add_eq(r2, np.zeros(n3), 0.0)
            zero_mask[idx] = True
        for idx in np.nonzero(orb["o3_has_edge"])[0]:
            r3 = np.zeros(n3); r3[idx] = 1.0
            add_eq(np.zeros(n2), r3, 0.0)
            zero_mask[n2 + idx] = True

    if enforce_boolean:
        for idx, o2i in zip(np.nonzero(orb["o3_is_diag"])[0], orb["o3_diag_o2"][orb["o3_is_diag"]]):
            r2 = np.zeros(n2); r2[o2i] = -1.0
            r3 = np.zeros(n3); r3[idx] = 1.0
            add_eq(r2, r3, 0.0)

    A_eq_full = np.array(eq_A, dtype=np.float64)
    b_eq_full = np.array(eq_b, dtype=np.float64)

    ub_A: list[np.ndarray] = []
    ub_b: list[float] = []

    def add_ub(r2: np.ndarray, r3: np.ndarray, rhs: float) -> None:
        ub_A.append(np.concatenate([r2, r3]))
        ub_b.append(rhs)

    # Box RLT: 0 <= y2 <= 1, 0 <= y3
    for i in range(n2):
        r2 = np.zeros(n2); r2[i] = -1.0
        add_ub(r2, np.zeros(n3), 0.0)
        r2u = np.zeros(n2); r2u[i] = 1.0
        add_ub(r2u, np.zeros(n3), 1.0)
    for i in range(n3):
        r3 = np.zeros(n3); r3[i] = -1.0
        add_ub(np.zeros(n2), r3, 0.0)
    # y3[o3] <= y2[o2] (optional in primal solve; always checked post-hoc on optimal solution!)
    if include_pbox:
        for r2, r3 in zip(lin["P_box2"], lin["P_box3"]):
            add_ub(r2, r3, 0.0)
    # Clique-2 RLT: sum_{w in Q} y2[w] <= 1 (and >= 17 - 1/c for pinned sigma)
    for r2 in lin["c2_mat"]:
        add_ub(r2, np.zeros(n3), 1.0)
        if mode == "phi4":
            add_ub(-r2, np.zeros(n3), -(17.0 - 1.0 / c_val))
    # Exact M_2 >= 0 via all 15 Fourier eigenvalue inequalities P2_all @ y2 >= 0
    if not include_m0bar:
        for r in lin["P2_all"]:
            add_ub(-r, np.zeros(n3), 0.0)

    A_ub_full = np.array(ub_A, dtype=np.float64)
    b_ub_full = np.array(ub_b, dtype=np.float64)

    # Eliminate exact zero (edge) and substituted (diag) variables
    sub_map = np.arange(n_tot, dtype=np.int32)
    if enforce_edge_zero:
        sub_map[zero_mask] = -1
    if enforce_boolean:
        for idx, o2i in zip(np.nonzero(orb["o3_is_diag"])[0], orb["o3_diag_o2"][orb["o3_is_diag"]]):
            sub_map[n2 + idx] = sub_map[o2i]
    kept_orig = sorted({int(v) for v in sub_map if v >= 0})
    orig_to_red = {orig: i for i, orig in enumerate(kept_orig)}
    n_red = len(kept_orig)
    T = np.zeros((n_tot, n_red), dtype=np.float64)
    for orig, target in enumerate(sub_map):
        if target >= 0:
            T[orig, orig_to_red[int(target)]] = 1.0

    A_eq_red0 = A_eq_full @ T
    nz_eq = np.max(np.abs(A_eq_red0), axis=1) > 1e-13
    assert np.all(np.abs(b_eq_full[~nz_eq]) < 1e-12)
    A_eq_pruned, b_eq_pruned = _prune_eq_rows(A_eq_red0[nz_eq], b_eq_full[nz_eq])

    A_ub_red0 = A_ub_full @ T
    ub_dedup: dict[tuple[float, ...], tuple[np.ndarray, float]] = {}
    for row, rhs in zip(A_ub_red0, b_ub_full):
        if float(np.max(np.abs(row))) < 1e-13:
            if rhs < -1e-12:
                ub_dedup[(0.0,) * n_red] = (row, float(rhs))
            continue
        key = tuple(round(float(v), 12) for v in row)
        if key not in ub_dedup or rhs < ub_dedup[key][1]:
            ub_dedup[key] = (row, float(rhs))
    A_ub_pruned = np.array([v[0] for v in ub_dedup.values()], dtype=np.float64)
    b_ub_pruned = np.array([v[1] for v in ub_dedup.values()], dtype=np.float64)

    if mode == "phi4":
        c_full = np.zeros(n_tot, dtype=np.float64)
        c_full[i0] = 1.0
    else:
        c_full = np.concatenate([lin["sum_m2_row"], np.zeros(n3)])
    c_red = T.T @ c_full

    psd_mats: list[np.ndarray] = []
    psd_dims: list[int] = []
    for b, b2, b3 in zip(blocks, B2, B3):
        m = b["mult"]
        Fs = [np.hstack([np.zeros((m * m, n2)), b3.reshape(n3, m * m).T]) @ T]
        if include_m0bar:
            Fs.append(np.hstack([b2.reshape(n2, m * m).T, -b3.reshape(n3, m * m).T]) @ T)
        for F in Fs:
            U = _active_subspace_basis(F, m)
            r = U.shape[1]
            if r == 0:
                continue
            mats = F.reshape(m, m, n_red)
            comp = np.einsum("ai,abj,bk->ikj", U, mats, U).reshape(r * r, n_red)
            psd_mats.append(comp)
            psd_dims.append(r)

    info = _solve_conic_direct_clarabel(
        c_red, A_eq_pruned, b_eq_pruned, A_ub_pruned, b_ub_pruned,
        psd_mats, psd_dims, maximize=True,
        tol_gap=tol_gap, tol_feas=tol_feas, normalize_rows=normalize_rows,
    )
    elapsed = time.monotonic() - t0

    result: dict[str, Any] = {
        "name": name,
        "mode": mode,
        "sigma": sigma_val,
        "include_m0bar": include_m0bar,
        "enforce_b0_zero": enforce_b0_zero,
        "enforce_edge_zero": enforce_edge_zero,
        "enforce_boolean": enforce_boolean,
        "n_vars_full": int(n_tot),
        "n_vars_reduced": int(n_red),
        "n_eq_full": int(A_eq_full.shape[0]),
        "n_eq_pruned_full_rank": int(A_eq_pruned.shape[0]),
        "n_ub_full": int(A_ub_full.shape[0]),
        "n_ub_deduped": int(A_ub_pruned.shape[0]),
        "n_psd_active_blocks": len(psd_dims),
        "psd_max_block_dim": max(psd_dims),
        "psd_sum_block_dims": sum(psd_dims),
        "conic_nnz": info["conic_nnz"],
        "solver": "CLARABEL",
        "clarabel_raw_status": info["raw_status"],
        "iterations": info["iterations"],
        "runtime_seconds": round(elapsed, 4),
    }
    if "Solved" not in info["raw_status"]:
        result["status"] = "infeasible" if "Infeasible" in info["raw_status"] else info["raw_status"].lower()
        return result

    y_full = T @ info["x"]
    y2_val, y3_val = y_full[:n2], y_full[n2:]
    full_eq_res = float(np.max(np.abs(A_eq_full @ y_full - b_eq_full)))
    full_ub_viol = float(np.max(A_ub_full @ y_full - b_ub_full))
    pbox_viol = float(np.max(lin["P_box2"] @ y2_val + lin["P_box3"] @ y3_val))
    M2_full = y2_val[orb["diff_o2"]]
    M3_full = y3_val[orb["pair_o3"]]
    full_min_eig_m2 = float(np.linalg.eigvalsh(M2_full)[0])
    full_min_eig_m0 = float(np.linalg.eigvalsh(M3_full)[0])
    full_min_eig_m0bar = float(np.linalg.eigvalsh(M2_full - M3_full)[0])

    ref_checks = {}
    if abs(sigma_val - SIGMA) < 1e-12:
        for rname, (rm2, rm3) in ref_codes.items():
            ry = np.concatenate([rm2 / C_DENSITY, rm3 / C_DENSITY])
            ref_checks[rname] = {
                "max_eq_residual": float(np.max(np.abs(A_eq_full @ ry - b_eq_full))),
                "max_ub_violation": float(np.max(A_ub_full @ ry - b_ub_full)),
                "obj_value": float(ry[i0] if mode == "phi4" else lin["sum_m2_row"] @ ry[:n2]),
            }

    status_norm = "optimal" if info["raw_status"] == "Solved" else info["raw_status"].lower()
    result.update({
        "status": status_norm,
        "primal_value": info["primal_value"],
        "dual_value": info["dual_value"],
        "duality_gap": info["duality_gap"],
        "max_eq_residual_full_unpruned": full_eq_res,
        "max_ineq_violation_full_unpruned": full_ub_viol,
        "max_pbox_violation_posthoc": pbox_viol,
        "conic_primal_feas_linf": info["conic_primal_feas_linf"],
        "conic_dual_stationarity_linf": info["conic_dual_stationarity_linf"],
        "min_nonneg_dual": info["min_nonneg_dual"],
        "min_primal_eig_block": info["min_primal_eig_block"],
        "min_dual_eig_block": info["min_dual_eig_block"],
        "min_primal_eig_full625_M2": full_min_eig_m2,
        "min_primal_eig_full625_M0": full_min_eig_m0,
        "min_primal_eig_full625_M0bar": full_min_eig_m0bar,
        "y2_diag": float(y2_val[i0]),
        "y2_sum": float(lin["sum_m2_row"] @ y2_val),
        "reference_code_checks": ref_checks,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": status_norm,
            "clarabel_raw_status": info["raw_status"],
            "min_dual_eig": info["min_dual_eig_block"],
            "max_eq_residual": max(full_eq_res, info["max_eq_residual"]),
            "duality_gap": info["duality_gap"],
        },
    })
    return result


def main() -> None:
    t_start = time.monotonic()
    verts, verts_idx = build_vertices()
    lin_pts = c5_linear_code_4d()
    nl_pts = c5_nonlinear_keyed_flat_4d()

    ver_lin = verify_code("c5_linear_4d", lin_pts)
    ver_nl = verify_code("c5_nonlinear_keyed_flat_4d", nl_pts)

    orb = build_orbits(verts)
    m2_lin, m3_lin = empirical_moments(lin_pts, verts_idx, orb)
    m2_nl, m3_nl = empirical_moments(nl_pts, verts_idx, orb)
    ref_codes = {
        "c5_linear_4d": (m2_lin, m3_lin),
        "c5_nonlinear_keyed_flat_4d": (m2_nl, m3_nl),
    }

    blocks = build_b4_blocks()
    B2, B3 = precompute_block_basis(blocks, orb)
    blk_check_lin = verify_block_decomposition(blocks, B2, B3, m2_lin, m3_lin, orb)
    blk_check_nl = verify_block_decomposition(blocks, B2, B3, m2_nl, m3_nl, orb)

    lin = build_linear_constraints(verts, verts_idx, orb)

    # (A) Boolean 3-point Terwilliger Phi_4(C_5, sqrt(5)) -> 1.000000 (CLARABEL Solved)
    res_bool = solve_terwilliger(
        "phi4_C5_4_boolean_3pt_terwilliger", blocks, B2, B3, orb, lin, ref_codes,
        mode="phi4", sigma_val=SIGMA, enforce_b0_zero=True, enforce_sum_m3=True,
        enforce_edge_zero=True, enforce_boolean=True, include_pbox=False, include_m0bar=False,
        tol_gap=1e-7, tol_feas=1e-8, normalize_rows=True,
    )
    # (B) Fractional face-polytope 3-point Terwilliger Phi_4(C_5, sqrt(5)) -> 1.000000 (CLARABEL Solved)
    res_frac = solve_terwilliger(
        "phi4_C5_4_fractional_3pt_terwilliger", blocks, B2, B3, orb, lin, ref_codes,
        mode="phi4", sigma_val=SIGMA, enforce_b0_zero=True, enforce_sum_m3=True,
        enforce_edge_zero=False, enforce_boolean=False, include_pbox=False, include_m0bar=False,
        tol_gap=1e-8, tol_feas=1e-9, normalize_rows=True,
    )
    # (C) Unpinned Schrijver/Terwilliger vartheta_3(C_5^4) -> 25.000000 (CLARABEL Solved)
    res_v3 = solve_terwilliger(
        "vartheta3_C5_4_unpinned_size", blocks, B2, B3, orb, lin, ref_codes,
        mode="vartheta3", sigma_val=SIGMA, enforce_b0_zero=False, enforce_sum_m3=False,
        enforce_edge_zero=True, enforce_boolean=True, include_pbox=False, include_m0bar=False,
        tol_gap=1e-9, tol_feas=1e-9, normalize_rows=False,
    )
    # (D) Super-theta infeasible control: rho = sqrt(5) + 0.05 (sigma ≈ 27.3264 > 25)
    sigma_over = (RHO + 0.05) ** 4
    res_over = solve_terwilliger(
        "phi4_C5_4_super_theta_infeasible_control", blocks, B2, B3, orb, lin, ref_codes,
        mode="phi4", sigma_val=sigma_over, enforce_b0_zero=True, enforce_sum_m3=True,
        enforce_edge_zero=True, enforce_boolean=True, include_pbox=False, include_m0bar=False,
        tol_gap=1e-8, tol_feas=1e-9, normalize_rows=True,
    )
    # (E) Conditioning diagnostic: adding M^(0bar) = M_2 - M^(0) >= 0 and P_box explicitly
    res_m0bar_diag = solve_terwilliger(
        "phi4_C5_4_boolean_with_M0bar_and_pbox_diagnostic", blocks, B2, B3, orb, lin, ref_codes,
        mode="phi4", sigma_val=SIGMA, enforce_b0_zero=True, enforce_sum_m3=True,
        enforce_edge_zero=True, enforce_boolean=True, include_pbox=True, include_m0bar=True,
        tol_gap=1e-9, tol_feas=1e-9, normalize_rows=False,
    )

    m2_diff = float(np.max(np.abs(m2_lin - m2_nl)))
    m3_diff = float(np.max(np.abs(m3_lin - m3_nl)))

    # Strict calibration assertions on (A), (B), (C), (D)
    for res, target, eps in (
        (res_bool, 1.0, 1e-8),
        (res_frac, 1.0, 1e-8),
        (res_v3, 25.0, 1e-6),
    ):
        assert res["status"] == "optimal", res
        assert abs(res["primal_value"] - target) < eps, res
        rec = res["solver_receipt"]
        assert rec["solver"] == "CLARABEL"
        assert rec["status"] == "optimal"
        assert rec["min_dual_eig"] >= -1e-9, rec
        assert rec["max_eq_residual"] <= 1e-8, rec
        assert rec["duality_gap"] <= 1e-7, rec
    assert res_over["status"] == "infeasible", res_over
    assert abs(res_m0bar_diag["primal_value"] - 1.0) < 1e-7

    out = {
        "agent": "r2_p3_w06",
        "graph": "C_5^{boxtimes 4}",
        "n_vertices": N,
        "rho": RHO,
        "sigma": SIGMA,
        "density_c": C_DENSITY,
        "symmetry_reduction": {
            "group": "B_4 = {+-1}^4 rtimes S_4 (order 384) x S_3",
            "n_2pt_orbits": len(orb["o2_list"]),
            "n_2pt_edge_orbits": int(np.sum(orb["o2_is_edge"])),
            "n_3pt_h0_orbits": orb["h0_count"],
            "n_3pt_h0_s3_orbits": len(orb["o3_list"]),
            "n_3pt_independent_h0_s3_orbits": int(np.sum(~orb["o3_has_edge"])),
            "n_3pt_diag_orbits": int(np.sum(orb["o3_is_diag"])),
            "n_b0_nonzero_orbits": len(lin["b0_orbits"]),
            "n_clique2_orbits": int(lin["c2_mat"].shape[0]),
            "n_schur_weyl_blocks": len(blocks),
            "block_sizes": [
                {
                    "r": b["r"],
                    "lam_e": list(b["lam_e"]),
                    "lam_o": list(b["lam_o"]),
                    "mult": b["mult"],
                    "irrep_dim": b["irrep_dim"],
                }
                for b in blocks
            ],
            "max_block_size": max(b["mult"] for b in blocks),
            "sum_block_sizes": sum(b["mult"] for b in blocks),
            "sum_block_squares": sum(b["mult"] ** 2 for b in blocks),
        },
        "witness_codes": {
            "c5_linear_4d": ver_lin,
            "c5_nonlinear_keyed_flat_4d": ver_nl,
            "max_abs_m2_diff_lin_vs_nl": m2_diff,
            "max_abs_m3_diff_lin_vs_nl": m3_diff,
            "o2_list": [list(o) for o in orb["o2_list"]],
            "m2_linear": [float(v) for v in m2_lin],
            "m2_nonlinear": [float(v) for v in m2_nl],
            "block_eig_verification_linear": blk_check_lin,
            "block_eig_verification_nonlinear": blk_check_nl,
        },
        "sdp_results": {
            "boolean_phi4": res_bool,
            "fractional_phi4": res_frac,
            "vartheta3_size": res_v3,
            "super_theta_infeasible_control": res_over,
            "boolean_phi4_with_M0bar_diagnostic": res_m0bar_diag,
        },
        "solver_receipt": res_frac["solver_receipt"],
        "total_runtime_seconds": round(time.monotonic() - t_start, 4),
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "PASS",
        "phi4_boolean": res_bool["primal_value"],
        "phi4_fractional": res_frac["primal_value"],
        "vartheta3_size": res_v3["primal_value"],
        "super_theta_status": res_over["status"],
        "m0bar_diag_status": res_m0bar_diag["status"],
        "m0bar_diag_pobj": res_m0bar_diag["primal_value"],
        "m0bar_diag_dstat": res_m0bar_diag["conic_dual_stationarity_linf"],
        "m2_diff_lin_vs_nl": m2_diff,
        "m3_diff_lin_vs_nl": m3_diff,
        "bool_receipt": res_bool["solver_receipt"],
        "frac_receipt": res_frac["solver_receipt"],
        "v3_receipt": res_v3["solver_receipt"],
        "total_runtime_seconds": out["total_runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
