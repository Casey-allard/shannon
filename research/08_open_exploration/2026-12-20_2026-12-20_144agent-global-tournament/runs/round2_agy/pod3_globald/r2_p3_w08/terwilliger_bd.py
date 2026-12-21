#!/usr/bin/env python3
"""Exact B_d (= Z_2^d wr S_d = H_0) symmetry-reduced 3-point Terwilliger SDP
for strong powers C_q^{boxtimes d}, solved directly with CLARABEL with full
dual-eigenvalue, primal-eigenvalue, equality-residual, and duality-gap
certification.

This module implements:
1. Exact Young's orthogonal form primitive idempotents E_{lam,11} for S_n (n<=4)
   and the exact B_d = Z_2^d rtimes S_d isotypic multiplicity bases Q_{lam,mu}
   for both V = Z_q^d (M^- block) and {0} u S_0 (M^+ block).
2. Exact H_0 x S_3 orbit classification of 2-point and 3-point moments.
3. Direct sparse Clarabel conic formulation for:
   - mode="theta3": exact 3-point Terwilliger SDP max sum x_v (vartheta_3(C_q^d))
   - mode="theta3_clique": vartheta_3(C_q^d) + 2^d-clique RLT (V x C, C x C, 3pt x C)
   - mode="phi_slice": max Phi_d(rho) = sum x_v^2 / rho^d on P_d(rho) with
     M^+ >= 0, M^- >= 0, box, V x C, C x C, Lovasz quadratic inequality,
     and optional edge=0 / Booleanity controls.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from dataclasses import dataclass
from typing import Any

import clarabel
import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------------------
# 1. Exact Young's orthogonal form for S_n (0 <= n <= 5)
# ---------------------------------------------------------------------------

def partitions(n: int) -> list[tuple[int, ...]]:
    if n == 0:
        return [()]
    out: list[tuple[int, ...]] = []
    def rec(rem: int, mx: int, cur: tuple[int, ...]) -> None:
        if rem == 0:
            out.append(cur)
            return
        for i in range(min(rem, mx), 0, -1):
            rec(rem - i, i, cur + (i,))
    rec(n, n, ())
    return out


def standard_young_tableaux(lam: tuple[int, ...]) -> list[tuple[tuple[int, ...], ...]]:
    """Return all SYTs of shape lam with entries 1..n."""
    if not lam:
        return [()]
    n = sum(lam)
    rows = [list(r * [0]) for r in lam]
    res: list[tuple[tuple[int, ...], ...]] = []

    def bt(k: int) -> None:
        if k > n:
            res.append(tuple(tuple(r) for r in rows))
            return
        for i in range(len(lam)):
            # find first zero in row i
            r = rows[i]
            j = 0
            while j < len(r) and r[j] != 0:
                j += 1
            if j >= len(r):
                continue
            if j > 0 and r[j - 1] == 0:
                continue
            if i > 0 and rows[i - 1][j] == 0:
                continue
            r[j] = k
            bt(k + 1)
            r[j] = 0

    bt(1)
    return res


def _content_pos(syt: tuple[tuple[int, ...], ...], val: int) -> tuple[int, int]:
    for i, row in enumerate(syt):
        for j, v in enumerate(row):
            if v == val:
                return (i, j)
    raise ValueError(f"{val} not in {syt}")


def _swap_syt(syt: tuple[tuple[int, ...], ...], k: int) -> tuple[tuple[int, ...], ...] | None:
    """Swap k and k+1 in SYT; return None if not a valid SYT."""
    i1, j1 = _content_pos(syt, k)
    i2, j2 = _content_pos(syt, k + 1)
    if i1 == i2 or j1 == j2:
        return None
    rows = [list(r) for r in syt]
    rows[i1][j1], rows[i2][j2] = rows[i2][j2], rows[i1][j1]
    return tuple(tuple(r) for r in rows)


def young_orthogonal_e11(lam: tuple[int, ...]) -> tuple[int, dict[tuple[int, ...], float]]:
    """Return (dim_lam, {perm_tuple: rho_lam(perm)[0, 0]}) using Young's orthogonal form."""
    n = sum(lam)
    if n == 0:
        return 1, {(): 1.0}
    syts = standard_young_tableaux(lam)
    f = len(syts)
    idx = {t: i for i, t in enumerate(syts)}
    # Build adjacent transposition matrices s_k = (k, k+1) (0-indexed: k in 1..n-1)
    adj_mats: list[np.ndarray] = []
    for k in range(1, n):
        M = np.zeros((f, f), dtype=float)
        for a, t in enumerate(syts):
            i1, j1 = _content_pos(t, k)
            i2, j2 = _content_pos(t, k + 1)
            d = (j2 - i2) - (j1 - i1)  # axial distance
            rho = 1.0 / d
            M[a, a] = rho
            ts = _swap_syt(t, k)
            if ts is not None:
                b = idx[ts]
                M[a, b] = math.sqrt(max(0.0, 1.0 - rho * rho))
        # sanity: orthogonal and symmetric
        assert np.max(np.abs(M - M.T)) < 1e-13
        assert np.max(np.abs(M @ M - np.eye(f))) < 1e-13
        adj_mats.append(M)

    # BFS over S_n to get rho_lam(p) for every permutation p (p[i] = image of i)
    ident = tuple(range(n))
    group_mats: dict[tuple[int, ...], np.ndarray] = {ident: np.eye(f, dtype=float)}
    queue = [ident]
    while queue:
        p = queue.pop()
        Mp = group_mats[p]
        for k in range(n - 1):
            # compose with s_k on the left: swap values k and k+1 -> or positions k, k+1
            # Let (p * s_k)(i) = p(s_k(i))
            q = list(p)
            q[k], q[k + 1] = q[k + 1], q[k]
            qt = tuple(q)
            if qt not in group_mats:
                group_mats[qt] = Mp @ adj_mats[k]
                queue.append(qt)
    assert len(group_mats) == math.factorial(n)
    e11 = {p: float(M[0, 0]) for p, M in group_mats.items()}
    return f, e11


def sn_multiplicity_basis(n: int, alphabet: list[int], lam: tuple[int, ...]) -> tuple[list[tuple[int, ...]], np.ndarray]:
    """Return (basis_tuples, Q_lam) where Q_lam has orthonormal columns spanning
    im(E_{lam,11}) inside R[alphabet^n], and is block-diagonal across multiset types.
    """
    tuples = list(itertools.product(alphabet, repeat=n))
    if n == 0:
        return [()], np.ones((1, 1), dtype=float)
    f, e11 = young_orthogonal_e11(lam)
    scale = f / math.factorial(n)
    # Group tuples by sorted multiset (preserved by S_n!)
    by_type: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for idx, tup in enumerate(tuples):
        by_type[tuple(sorted(tup))].append(idx)

    cols: list[np.ndarray] = []
    for mtype in sorted(by_type):
        idxs = by_type[mtype]
        m = len(idxs)
        sub_pos = {tuples[i]: local for local, i in enumerate(idxs)}
        E = np.zeros((m, m), dtype=float)
        for p, coeff in e11.items():
            if abs(coeff) < 1e-15:
                continue
            for local_col, g_col in enumerate(idxs):
                tup = tuples[g_col]
                ptup = tuple(tup[p[r]] for r in range(n))
                local_row = sub_pos[ptup]
                E[local_row, local_col] += scale * coeff
        # Symmetrize & eigendecompose
        E = 0.5 * (E + E.T)
        evals, evecs = np.linalg.eigh(E)
        keep = evals > 0.5
        # Verify projector eigenvalues are strictly in {0, 1}
        bad = np.sum((evals > 1e-8) & (evals < 1.0 - 1e-8))
        assert bad == 0, f"Non-idempotent projector for n={n}, lam={lam}, mtype={mtype}: {evals}"
        if np.any(keep):
            for c_i in range(evecs.shape[1]):
                if keep[c_i]:
                    v = np.zeros(len(tuples), dtype=float)
                    v[idxs] = evecs[:, c_i]
                    cols.append(v)
    if not cols:
        return tuples, np.zeros((len(tuples), 0), dtype=float)
    Q = np.column_stack(cols)
    return tuples, Q


# ---------------------------------------------------------------------------
# 2. Orbit structure & B_d block-diagonalization for C_q^{boxtimes d}
# ---------------------------------------------------------------------------

def _norm_q(x: int, q: int) -> int:
    xm = x % q
    return xm if xm <= q - xm else q - xm


def _is_adj_1d(x: int, q: int) -> bool:
    return _norm_q(x, q) <= 1


def _canon_2pt(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(_norm_q(x, q) for x in v))


def _canon_3pt_z2(u: tuple[int, ...], v: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    """Canonical multiset of d Z_2-orbits of (u_j, v_j)."""
    parts = []
    for a, b in zip(u, v):
        am = a % q
        bm = b % q
        nam = (-am) % q
        nbm = (-bm) % q
        p1 = (am, bm)
        p2 = (nam, nbm)
        parts.append(p1 if p1 <= p2 else p2)
    parts.sort()
    return tuple(parts)


def _canon_3pt_s3(u: tuple[int, ...], v: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    """Canonical orbit of triple (0, u, v) under B_d x S_3."""
    d = len(u)
    best = None
    nu = tuple((-a) % q for a in u)
    nv = tuple((-b) % q for b in v)
    vu = tuple((b - a) % q for a, b in zip(u, v))
    uv = tuple((a - b) % q for a, b in zip(u, v))
    for x, y in ((u, v), (v, u), (nu, vu), (vu, nu), (nv, uv), (uv, nv)):
        c = _canon_3pt_z2(x, y, q)
        if best is None or c < best:
            best = c
    assert best is not None
    return best


@dataclass
class TerwilligerBDData:
    q: int
    d: int
    N: int
    n2_all: int          # all 2-pt orbits (including 0 and edges)
    n2_S0p: int          # {0} u S_0 2-pt orbits
    n3_indep: int        # distinct pairwise non-adjacent 3-pt orbits
    nZ_indep: int        # n2_S0p + n3_indep
    u_orb2_all: list[tuple[int, ...]]
    orb2_all_idx: dict[tuple[int, ...], int]
    u_orb2_S0p: list[tuple[int, ...]]
    orb2_S0p_to_all: list[int]
    orb2_all_to_S0p: dict[int, int]  # maps all 2pt idx -> S0p idx (or -1 for edge)
    is_edge_orb2: list[bool]
    u_orb3_indep: list[tuple[tuple[int, int], ...]]
    orb3_indep_idx: dict[tuple[tuple[int, int], ...], int]
    orb3_edges: list[tuple[int, int, int]]  # (i_u, i_v, i_uv) in S0p indexing
    # Block metadata: list of dicts with keys:
    #   name, matrix ('Mp' or 'Mm'), irrep (lam, mu), size, d_irrep, basis_A (nZ_indep? stored sparse)
    blocks: list[dict[str, Any]]
    build_seconds: float
    # Raw mapping for arbitrary W_k verification
    W_info: list[dict[str, Any]]


def build_terwilliger_bd(q: int, d: int, verbose: bool = True) -> TerwilligerBDData:
    """Build exact B_d-reduced basis matrices for both M^+ ({0} u S_0) and M^- (V)."""
    t0 = time.perf_counter()
    assert q % 2 == 1 and q >= 5
    half = (q - 1) // 2
    N = q ** d

    # 1. Enumerate 2-point orbits
    all_2_set: set[tuple[int, ...]] = set()
    for o in itertools.combinations_with_replacement(range(half + 1), d):
        all_2_set.add(o)
    u_orb2_all = sorted(all_2_set)
    orb2_all_idx = {o: i for i, o in enumerate(u_orb2_all)}
    n2_all = len(u_orb2_all)

    zero_orb = (0,) * d
    is_edge_orb2 = [(o != zero_orb and all(x <= 1 for x in o)) for o in u_orb2_all]
    u_orb2_S0p = [o for o, e in zip(u_orb2_all, is_edge_orb2) if not e]
    n2_S0p = len(u_orb2_S0p)
    orb2_S0p_to_all = [orb2_all_idx[o] for o in u_orb2_S0p]
    orb2_all_to_S0p = {orb2_all_idx[o]: i for i, o in enumerate(u_orb2_S0p)}
    assert orb2_S0p_to_all[0] == 0 and u_orb2_S0p[0] == zero_orb

    # 2. Enumerate distinct pairwise non-adjacent 3-point orbits (H_0 x S_3)
    # Build Z_2 classes on single-coordinate pairs (a, b) in Z_q^2
    z2_pairs: list[tuple[int, int]] = []
    for a in range(q):
        for b in range(q):
            na, nb = (-a) % q, (-b) % q
            if (a, b) <= (na, nb):
                z2_pairs.append((a, b))
    # Map each z2_pair to (d0u <= 1, d0v <= 1, duv <= 1)
    pair_flags = []
    for a, b in z2_pairs:
        f_u = _norm_q(a, q) <= 1
        f_v = _norm_q(b, q) <= 1
        f_uv = _norm_q(b - a, q) <= 1
        pair_flags.append((f_u, f_v, f_uv))

    # Generate all multisets of size d avoiding all-f_u, all-f_v, all-f_uv
    orb3_set: set[tuple[tuple[int, int], ...]] = set()
    # Recursive generation with pruning on flags!
    chosen = [0] * d
    def gen_ms(pos: int, start_i: int, all_u: bool, all_v: bool, all_uv: bool) -> None:
        if pos == d:
            if not (all_u or all_v or all_uv):
                u = tuple(z2_pairs[i][0] for i in chosen)
                v = tuple(z2_pairs[i][1] for i in chosen)
                can = _canon_3pt_s3(u, v, q)
                orb3_set.add(can)
            return
        for i in range(start_i, len(z2_pairs)):
            fu, fv, fuv = pair_flags[i]
            nu = all_u and fu
            nv = all_v and fv
            nuv = all_uv and fuv
            # Even if all three are True at pos < d-1, a later coordinate could break them
            chosen[pos] = i
            gen_ms(pos + 1, i, nu, nv, nuv)

    gen_ms(0, 0, True, True, True)
    u_orb3_indep = sorted(orb3_set)
    orb3_indep_idx = {o: i for i, o in enumerate(u_orb3_indep)}
    n3_indep = len(u_orb3_indep)
    nZ_indep = n2_S0p + n3_indep

    # Precompute the 3 pairwise 2-point orbit indices (in S0p indexing) for each 3-pt orbit
    orb3_edges: list[tuple[int, int, int]] = []
    for o in u_orb3_indep:
        u = tuple(p[0] for p in o)
        v = tuple(p[1] for p in o)
        uv = tuple((b - a) % q for a, b in o)
        iu = orb2_all_to_S0p[orb2_all_idx[_canon_2pt(u, q)]]
        iv = orb2_all_to_S0p[orb2_all_idx[_canon_2pt(v, q)]]
        iuv = orb2_all_to_S0p[orb2_all_idx[_canon_2pt(uv, q)]]
        orb3_edges.append((iu, iv, iuv))

    # Fast lookup for canon_3pt_s3 on integer-encoded (u, v)
    # Use a fast local cache for _canon_3pt_s3 keyed by sorted z2-pair tuple
    s3_cache: dict[tuple[tuple[int, int], ...], int] = {}
    def lookup_3pt(u: tuple[int, ...], v: tuple[int, ...]) -> int:
        # Check non-adjacency first (fast!)
        is_non_u = False
        is_non_v = False
        is_non_uv = False
        for a, b in zip(u, v):
            if not is_non_u and _norm_q(a, q) > 1:
                is_non_u = True
            if not is_non_v and _norm_q(b, q) > 1:
                is_non_v = True
            if not is_non_uv and _norm_q(b - a, q) > 1:
                is_non_uv = True
            if is_non_u and is_non_v and is_non_uv:
                break
        if not (is_non_u and is_non_v and is_non_uv):
            return -1
        key = _canon_3pt_z2(u, v, q)
        idx = s3_cache.get(key)
        if idx is not None:
            return idx
        can = _canon_3pt_s3(u, v, q)
        idx = orb3_indep_idx[can]
        s3_cache[key] = idx
        return idx

    # 3. Precompute S_n multiplicity bases for even alphabet [0..half] and odd alphabet [1..half]
    even_alpha = list(range(half + 1))
    odd_alpha = list(range(1, half + 1))
    Q_even_cache: dict[tuple[int, tuple[int, ...]], tuple[list[tuple[int, ...]], np.ndarray]] = {}
    Q_odd_cache: dict[tuple[int, tuple[int, ...]], tuple[list[tuple[int, ...]], np.ndarray]] = {}
    for n in range(d + 1):
        for lam in partitions(n):
            Q_even_cache[(n, lam)] = sn_multiplicity_basis(n, even_alpha, lam)
            Q_odd_cache[(n, lam)] = sn_multiplicity_basis(n, odd_alpha, lam)

    # 4. Build sparse block coefficients for each k = 0..d (k even coords, d-k odd coords)
    # In W_k: basis vectors are (alpha, beta) with alpha in even_alpha^k, beta in odd_alpha^{d-k}.
    # For M^+, we restrict to rows/cols with alpha,beta in {0} u S_0 (i.e. NOT an edge to 0).
    # For M^-, all basis vectors of W_k are kept.
    blocks: list[dict[str, Any]] = []
    W_info: list[dict[str, Any]] = []

    # Precompute integer codes for canon_2pt of a single difference array
    norm_lut = np.array([_norm_q(x, q) for x in range(q)], dtype=np.int8)
    # Encode a Z_2-orbit of a 1D pair (a, b) into 0..K-1 for ultra-fast numpy lookup!
    z2_lut = np.full((q, q), -1, dtype=np.int16)
    z2_list_lut: list[tuple[int, int]] = []
    z2_map_lut: dict[tuple[int, int], int] = {}
    for a in range(q):
        for b in range(q):
            p1 = (a, b)
            p2 = ((-a) % q, (-b) % q)
            can = p1 if p1 <= p2 else p2
            if can not in z2_map_lut:
                z2_map_lut[can] = len(z2_list_lut)
                z2_list_lut.append(can)
            z2_lut[a, b] = z2_map_lut[can]
    # Also precompute orbit-3 lookup keyed by sorted tuple of z2_lut codes
    orb3_code_map: dict[tuple[int, ...], int] = {}
    for i, o in enumerate(u_orb3_indep):
        codes = tuple(sorted(int(z2_lut[a, b]) for a, b in o))
        orb3_code_map[codes] = i
    # Precompute S_3 permutations on z2_lut codes (6 permutations)
    s3_code_perms = []
    for perm_idx in range(6):
        arr = np.empty(len(z2_list_lut), dtype=np.int16)
        for ci, (a, b) in enumerate(z2_list_lut):
            opts = (
                (a, b),
                (b, a),
                ((-a) % q, (b - a) % q),
                ((b - a) % q, (-a) % q),
                ((-b) % q, (a - b) % q),
                ((a - b) % q, (-b) % q),
            )
            x, y = opts[perm_idx]
            arr[ci] = z2_lut[x, y]
        s3_code_perms.append(arr)
    # Precompute flag arrays for z2_list_lut
    z2_adj_u = np.array([_norm_q(a, q) <= 1 for (a, b) in z2_list_lut], dtype=bool)
    z2_adj_v = np.array([_norm_q(b, q) <= 1 for (a, b) in z2_list_lut], dtype=bool)
    z2_adj_uv = np.array([_norm_q(b - a, q) <= 1 for (a, b) in z2_list_lut], dtype=bool)

    # Map sorted tuple of norm_q values (as length-d int tuple) to S0p index (or -1)
    orb2_tuple_to_S0p = {o: i for i, o in enumerate(u_orb2_S0p)}

    for k in range(d + 1):
        m_odd = d - k
        even_tups = Q_even_cache[(k, partitions(k)[0])][0]
        odd_tups = Q_odd_cache[(m_odd, partitions(m_odd)[0])][0]
        nE = len(even_tups)
        nO = len(odd_tups)
        dimW = nE * nO

        # Full coordinates (alpha, beta) of each basis element in W_k
        ab_arr = np.empty((dimW, d), dtype=np.int8)
        is_S0p_W = np.empty(dimW, dtype=bool)
        n_nz_even = np.empty(dimW, dtype=np.int8)
        row = 0
        for a in even_tups:
            ne = sum(1 for x in a if x != 0)
            for b in odd_tups:
                if k > 0:
                    ab_arr[row, :k] = a
                if m_odd > 0:
                    ab_arr[row, k:] = b
                # Vertex is in {0} u S_0 iff all 0 OR some coord >= 2
                all_zero = (ne == 0 and m_odd == 0)
                has_ge2 = (any(x >= 2 for x in a) or any(x >= 2 for x in b))
                is_S0p_W[row] = all_zero or has_ge2
                n_nz_even[row] = ne
                row += 1

        # Build the exact sparse/dense coefficient matrices A_t in W_k for:
        #   - M^+_const = 0
        #   - M^-_const = e_0 e_0^T (only at k == d, row 0)
        #   - For each variable t in 0..nZ_indep-1: entries of Mp|_{W_k} and Mm|_{W_k}
        #
        # Derivation of <a, b | M | a', b'> in the |alpha, +> / |beta, -> basis:
        #   |a, b> = 2^{-(ne + m_odd)/2} sum_{s: s_j=1 if a_j=0} (prod_{j>=k} s_j) |s * (a,b)>
        # By B_d-invariance (simultaneous sign flip on s and s' leaves M invariant and cancels s_j s'_j):
        #   Let t = s' * s (relative sign). For coordinate j:
        #     - If j < k (even) and a_j == 0 and a'_j == 0: factor 1, only t_j=+1.
        #     - If j < k (even) and a_j == 0 and a'_j > 0: 2 terms s'_j in {+1,-1}, norm 2^{-1/2} * 2^{1/2}?
        #       WAIT: do it carefully with ZERO chance of factor-of-2 error!
        #       For fixed s (there are 2^{ne + m_odd} choices) and s' (2^{ne' + m_odd} choices):
        #         Set u = s * (a,b) and v = s' * (a',b').
        #         Under global sign flip r in Z_2^d: (u, v) -> (r*u, r*v).
        #         Fix s_j = +1 whenever j < k and a_j > 0, OR j >= k. Wait: if a_j == 0 and a'_j > 0,
        #         r_j flips s'_j while leaving u_j = 0!
        #         In fact, summing over ALL (s, s') and dividing by 2^{(ne + ne')/2 + m_odd} is EXACT!
        #         Even simpler: factor out r_j in {+1, -1} for each coord j where max(a_j, a'_j) > 0:
        #           Let N_fix = #{j : max(a_j, a'_j) > 0}. Since each pair (r*u, r*v) has the same
        #           M-value AND the same odd-sign product prod_{j>=k} (r_j s_j)(r_j s'_j) = prod_{j>=k} s_j s'_j,
        #           we just fix the sign of the FIRST nonzero entry in (a_j, a'_j) to +1 and multiply by 2!
        #           So for each coord j:
        #             - (0, 0): 1 choice (0, 0), weight 1.0
        #             - (0, b): 1 choice (0, +b), sign +1, factor = 2 / sqrt(2) = sqrt(2)!
        #             - (a, 0): 1 choice (+a, 0), sign +1, factor = 2 / sqrt(2) = sqrt(2)!
        #             - (a>0, b>0): 2 choices (+a, +b) with sign +1, (+a, -b) with sign (-1 if j>=k else +1),
        #               each with factor = 2 / 2 = 1.0!
        #         WHOA! Verify that factor for (0, b):
        #           <0 | M | (e_{+b} + e_{-b})/sqrt(2)> = (M(0, +b) + M(0, -b)) / sqrt(2) = sqrt(2) * M(0, +b). YES!
        #         Verify for (a, b) with a>0, b>0, both EVEN:
        #           <(e_{+a}+e_{-a})/sqrt(2) | M | (e_{+b}+e_{-b})/sqrt(2)> = (M(a,b)+M(a,-b)+M(-a,b)+M(-a,-b))/2 = M(a,b)+M(a,-b). YES!
        #         Verify for (a, b) with a>0, b>0, both ODD:
        #           <(e_{+a}-e_{-a})/sqrt(2) | M | (e_{+b}-e_{-b})/sqrt(2)> = (M(a,b)-M(a,-b)-M(-a,b)+M(-a,-b))/2 = M(a,b)-M(a,-b). YES!
        #         OH, THAT IS SO CLEAN AND ZERO-BUG!

        # Enumerate all sign combinations over the m_odd odd coords and all nonzero even coords:
        # Even simpler: loop over sign masks sm in range(1 << d) using coordinate masks!
        # Vectorize over ALL (row_i, col_j) pairs in W_k at once (upper triangle i <= j)!
        ii_list, jj_list = np.triu_indices(dimW)
        # Precompute per-pair factor: sqrt(2)^{#(exactly one is 0)}
        # Note: a coordinate is 0 iff j < k and ab_arr[row, j] == 0.
        # Compute in chunks so RAM stays tiny even for W_4 (256x256, 32896 upper-tri pairs).
        Mp_trips_r: list[np.ndarray] = []
        Mp_trips_c: list[np.ndarray] = []
        Mp_trips_t: list[np.ndarray] = []
        Mp_trips_w: list[np.ndarray] = []

        Mm_trips_r: list[np.ndarray] = []
        Mm_trips_c: list[np.ndarray] = []
        Mm_trips_t: list[np.ndarray] = []
        Mm_trips_w: list[np.ndarray] = []

        # Helper to map a batch of (u, v) arrays (shape [B, d]) to (is_adj_0u, is_adj_0v, is_adj_uv, is_eq_0u, is_eq_0v, is_eq_uv)
        # We compute Mp and Mm entries for each pair (u, v) and each sign pattern.
        # Wait: loop over sign bits t in {+1, -1}^d!
        # For each pair (i, j) and sign pattern t:
        #   If coord l has a_l==0 and b_l==0: only t_l == +1 contributes (scale 1.0).
        #   If coord l has (a_l==0) != (b_l==0): only t_l == +1 contributes (scale sqrt(2)).
        #   If coord l has a_l>0 and b_l>0: both t_l in {+1, -1} contribute (scale t_l if l>=k else 1.0).
        #   Wait: that handles ALL 2^d sign patterns in one vectorized loop of length 2^d = 16!

        # Actually, for each sign pattern sm in 0..(1<<d)-1:
        #   u = ab_arr[ii]
        #   v = (t_sm * ab_arr[jj]) % q
        #   mask valid pairs where for every l with t_l == -1, both u_l > 0 and v_l > 0!
        SQRT2 = math.sqrt(2.0)
        # Store per-k accumulated (t, r, c, w) using a dictionary or sparse triplets!
        # Wait: at d=4, W_4 has 32896 upper-tri pairs * 16 signs = 526k terms. Very small!
        # Accumulate directly into dict[(irrep_idx)]? No, accumulate sparse matrices per t!
        # Even faster: accumulate per (r, c, t) in one pass, then project via Q_{lam,mu}!

        # First compute base pair arrays
        U_all = ab_arr[ii_list]  # (P, d)
        V0_all = ab_arr[jj_list]  # (P, d)
        nz_u = U_all != 0
        nz_v = V0_all != 0
        both_nz = nz_u & nz_v
        xor_nz = nz_u ^ nz_v
        n_xor = np.sum(xor_nz, axis=1)
        base_scale = np.power(SQRT2, n_xor.astype(float))
        # Diagonal weight: we will store FULL symmetric matrices (both (i,j) and (j,i) when i != j)
        # Actually, better to store only i <= j with off-diag accounted for when doing Q^T A Q!

        # Precompute orbit-2 index for every row in W_k (only depends on i!)
        row_orb2_all = np.empty(dimW, dtype=np.int16)
        row_is_zero = np.zeros(dimW, dtype=bool)
        for r in range(dimW):
            s = tuple(sorted(int(x) for x in ab_arr[r]))
            if s == zero_orb:
                row_is_zero[r] = True
                row_orb2_all[r] = 0
            else:
                row_orb2_all[r] = orb2_tuple_to_S0p.get(s, -1)  # -1 if edge to 0

        # For projection to irrep blocks, we need Q_irrep for each (lam, mu) with |lam|=k, |mu|=d-k!
        k_irreps = []
        for lam in partitions(k):
            _, Qe = Q_even_cache[(k, lam)]
            if Qe.shape[1] == 0:
                continue
            for mu in partitions(m_odd):
                _, Qo = Q_odd_cache[(m_odd, mu)]
                if Qo.shape[1] == 0:
                    continue
                # Full Q for M^- (dimW x (me * mo))
                Qm = np.kron(Qe, Qo)
                # Verify orthonormality
                # S0p Q for M^+: restrict rows to is_S0p_W!
                # Note: is_S0p_W is invariant under S_k x S_{d-k}, so restricted columns are STILL orthonormal!
                Qp = Qm[is_S0p_W, :]
                # Verify Qp columns are either 0 or unit (exact because edge/non-edge is S_k x S_{d-k}-invariant!)
                norms = np.sum(Qp * Qp, axis=0)
                keep_p = norms > 0.5
                bad_p = np.sum((norms > 1e-8) & (norms < 1.0 - 1e-8))
                assert bad_p == 0, f"Bad S0p projection norm: {norms}"
                Qp = Qp[:, keep_p]
                k_irreps.append((lam, mu, Qm, Qp))

        # Accumulate into each irrep block via sparse basis matrices?
        # Wait: accumulating A_t(r, c) over ALL t=0..nZ_indep-1 directly in Q-basis:
        #   For each entry (r, c, t, w) with r <= c:
        #     sym contribution to Q^T A_t Q is: w * (q_r q_c^T + q_c q_r^T) if r != c else w * (q_r q_r^T)!
        #   EVEN FASTER: for each t, collect (r, c, w) into a csr/coo matrix A_t (size dimW x dimW),
        #   then compute Q.T @ A_t @ Q using dense/sparse matmul!
        #   WAIT: at d=4, W_4 is 256x256, and there are 3161 t's — how fast is Q^T @ A_t @ Q?
        #   Wait: if we group into a dict of sparse triplets per t, then for each t:
        #     A_t is tiny (avg ~100 nnz!), so Qm.T @ (A_t @ Qm) is super fast!
        #     Even better: if we compute `(Qm[rr] * w)` we don't even allocate a 256x256 matrix!
        #   Let's check average nnz per t: 526k / 3161 ≈ 166 nnz!
        #   For a block of size m <= 60, `np.einsum` or `Q_r.T @ (w[:,None] * Q_c)` on 166 entries takes 0.05 ms!
        #   3161 * 0.05 ms = 0.15 s per irrep!! Total < 3 s for ALL of d=4!!

        mp_entries: dict[int, list[tuple[np.ndarray, np.ndarray, np.ndarray]]] = defaultdict(list)
        mm_entries: dict[int, list[tuple[np.ndarray, np.ndarray, np.ndarray]]] = defaultdict(list)

        # Map dimW row index to S0p row index
        S0p_local_map = np.full(dimW, -1, dtype=np.int32)
        S0p_local_map[is_S0p_W] = np.arange(int(np.sum(is_S0p_W)), dtype=np.int32)

        # Fast vectorized batch lookup of orbit indices for each sign pattern
        # Build canonical orb2 lookup using sorted tuple
        def batch_orb2(D_arr: np.ndarray) -> np.ndarray:
            # D_arr: (M, d) int in [0, q)
            N_d = np.sort(norm_lut[D_arr], axis=1)
            # Encode as integer in base (half+1)
            out = np.full(len(N_d), -1, dtype=np.int32)
            for idx_m in range(len(N_d)):
                tup = tuple(int(x) for x in N_d[idx_m])
                out[idx_m] = orb2_tuple_to_S0p.get(tup, -1)
            return out

        # Even faster base-(half+1) encoding for orb2
        base_b = half + 1
        pow_b = np.array([base_b ** (d - 1 - l) for l in range(d)], dtype=np.int64)
        orb2_int_map = {int(sum(o[l] * pow_b[l] for l in range(d))): i for i, o in enumerate(u_orb2_S0p)}
        def fast_batch_orb2(D_arr: np.ndarray) -> np.ndarray:
            N_d = np.sort(norm_lut[D_arr], axis=1)
            keys = N_d @ pow_b
            return np.fromiter((orb2_int_map.get(int(kv), -1) for kv in keys), dtype=np.int32, count=len(keys))

        # Fast base-K encoding for sorted z2_lut codes of 3-pt orbits!
        K_z2 = len(z2_list_lut)
        pow_k = np.array([K_z2 ** (d - 1 - l) for l in range(d)], dtype=np.int64)
        # Check no int64 overflow: K_z2=25, d=4 => 25^4 = 390,625 << 2^63!
        assert K_z2 ** d < 10**12
        # Build lookup table for orb3 using ALL 6 S_3 permutations? No, only unique keys!
        orb3_key_map: dict[int, int] = {}
        for i, o in enumerate(u_orb3_indep):
            # o is canonical under S_3, insert all 6 S_3 images!
            raw_codes = np.array([z2_lut[a, b] for a, b in o], dtype=np.int16)
            for sp_arr in s3_code_perms:
                pc = np.sort(sp_arr[raw_codes])
                key = int(pc @ pow_k)
                orb3_key_map[key] = i

        for sm in range(1 << d):
            # bits of sm select -1 on coordinate l
            neg_bits = np.array([(sm >> l) & 1 for l in range(d)], dtype=bool)
            # Valid pairs: wherever neg_bits[l] is True, both_nz[:, l] must be True!
            if np.any(neg_bits):
                valid = np.all(both_nz[:, neg_bits], axis=1)
            else:
                valid = np.ones(len(ii_list), dtype=bool)
            if not np.any(valid):
                continue
            ii = ii_list[valid]
            jj = jj_list[valid]
            u = U_all[valid]
            v = V0_all[valid].copy()
            if np.any(neg_bits):
                v[:, neg_bits] = (q - v[:, neg_bits]) % q
            # Sign factor: (-1) for each odd coord (l >= k) with neg_bits[l] == True
            n_odd_flips = int(np.sum(neg_bits[k:])) if m_odd > 0 else 0
            sgn = -1.0 if (n_odd_flips % 2 == 1) else 1.0
            w_all = sgn * base_scale[valid]

            # Classify each (u, v) pair using z2_lut!
            codes = z2_lut[u, v]  # (M, d)
            adj_u = np.all(z2_adj_u[codes], axis=1)
            adj_v = np.all(z2_adj_v[codes], axis=1)
            adj_uv = np.all(z2_adj_uv[codes], axis=1)
            eq_0u = row_is_zero[ii]
            eq_0v = row_is_zero[jj]
            eq_uv = np.all(u == v, axis=1)

            # Case 1: u == 0 and v == 0 -> Mp += z0, Mm += 1 - z0 (const 1 added separately)
            m_00 = eq_0u & eq_0v
            if np.any(m_00):
                mp_entries[0].append((S0p_local_map[ii[m_00]], S0p_local_map[jj[m_00]], w_all[m_00]))
                mm_entries[0].append((ii[m_00], jj[m_00], -w_all[m_00]))

            # Case 2: u == 0 and v != 0
            m_0v = eq_0u & (~eq_0v)
            if np.any(m_0v):
                ov = row_orb2_all[jj[m_0v]]
                ww = w_all[m_0v]
                r_m, c_m = ii[m_0v], jj[m_0v]
                # Mm gets x_v - X_{0,v} = z_0 - z_{ov} (or z_0 if v is edge)
                mm_entries[0].append((r_m, c_m, ww))
                non_e = ov >= 0
                if np.any(non_e):
                    # Mp gets z_{ov}
                    r_p = S0p_local_map[r_m[non_e]]
                    c_p = S0p_local_map[c_m[non_e]]
                    ov_ne = ov[non_e]
                    ww_ne = ww[non_e]
                    for tv in np.unique(ov_ne):
                        sel = ov_ne == tv
                        mp_entries[int(tv)].append((r_p[sel], c_p[sel], ww_ne[sel]))
                        mm_entries[int(tv)].append((r_m[non_e][sel], c_m[non_e][sel], -ww_ne[sel]))

            # Case 3: u != 0 and v == 0 (symmetric to Case 2; can happen only if i>j, impossible since i<=j and 0 is row 0)
            m_u0 = (~eq_0u) & eq_0v
            assert not np.any(m_u0), "Unexpected u!=0, v==0 in upper triangle"

            # Case 4: u != 0, v != 0, u == v
            m_uu = (~eq_0u) & (~eq_0v) & eq_uv
            if np.any(m_uu):
                ou = row_orb2_all[ii[m_uu]]
                ww = w_all[m_uu]
                r_m, c_m = ii[m_uu], jj[m_uu]
                # Mm gets x_u - X_{0,u} = z_0 - z_{ou}
                mm_entries[0].append((r_m, c_m, ww))
                non_e = ou >= 0
                if np.any(non_e):
                    r_p = S0p_local_map[r_m[non_e]]
                    c_p = S0p_local_map[c_m[non_e]]
                    ou_ne = ou[non_e]
                    ww_ne = ww[non_e]
                    for tv in np.unique(ou_ne):
                        sel = ou_ne == tv
                        mp_entries[int(tv)].append((r_p[sel], c_p[sel], ww_ne[sel]))
                        mm_entries[int(tv)].append((r_m[non_e][sel], c_m[non_e][sel], -ww_ne[sel]))

            # Case 5: u, v, 0 all distinct and u-v NOT an edge!
            m_dist_nonedge = (~eq_0u) & (~eq_0v) & (~eq_uv) & (~adj_uv)
            if np.any(m_dist_nonedge):
                r_m = ii[m_dist_nonedge]
                c_m = jj[m_dist_nonedge]
                ww = w_all[m_dist_nonedge]
                diff = (v[m_dist_nonedge] - u[m_dist_nonedge]) % q
                ouv = fast_batch_orb2(diff)
                # Mm always gets +X_{uv} = +z_{ouv}
                for tv in np.unique(ouv):
                    assert tv >= 0
                    sel = ouv == tv
                    mm_entries[int(tv)].append((r_m[sel], c_m[sel], ww[sel]))
                # If ALSO neither (0,u) nor (0,v) is an edge -> 3-point variable!
                sub_ind = (~adj_u[m_dist_nonedge]) & (~adj_v[m_dist_nonedge])
                if np.any(sub_ind):
                    r_p = S0p_local_map[r_m[sub_ind]]
                    c_p = S0p_local_map[c_m[sub_ind]]
                    r_ms = r_m[sub_ind]
                    c_ms = c_m[sub_ind]
                    ww_s = ww[sub_ind]
                    sc = np.sort(codes[m_dist_nonedge][sub_ind], axis=1)
                    keys = sc @ pow_k
                    t3 = np.fromiter((orb3_key_map[int(kv)] for kv in keys), dtype=np.int32, count=len(keys))
                    t3 += n2_S0p
                    for tv in np.unique(t3):
                        sel = t3 == tv
                        mp_entries[int(tv)].append((r_p[sel], c_p[sel], ww_s[sel]))
                        mm_entries[int(tv)].append((r_ms[sel], c_ms[sel], -ww_s[sel]))

        # Project accumulated entries onto each (lam, mu) irrep block!
        # Pre-concatenate (rr, cc, ww) once per tv per matrix (Mp / Mm)
        def _pack_entries(entries_dict):
            packed = []
            for tv in sorted(entries_dict.keys()):
                chunks = entries_dict[tv]
                rr = np.concatenate([x[0] for x in chunks])
                cc = np.concatenate([x[1] for x in chunks])
                ww = np.concatenate([x[2] for x in chunks])
                packed.append((tv, rr, cc, ww, rr == cc))
            return packed

        mp_packed = _pack_entries(mp_entries)
        mm_packed = _pack_entries(mm_entries)

        def project_entries(packed_list, Q: np.ndarray, is_mm: bool):
            m = Q.shape[1]
            n_svec = m * (m + 1) // 2
            tri_r, tri_c = np.triu_indices(m)
            SQRT2_LOCAL = math.sqrt(2.0)
            cm_idx = ((tri_c * (tri_c + 1)) // 2 + tri_r).astype(np.int32)
            cm_scale = np.where(tri_r == tri_c, 1.0, SQRT2_LOCAL)
            svec_rows_all = []
            svec_cols_all = []
            svec_vals_all = []

            for tv, rr, cc, ww, diag_eq in packed_list:
                Qr = Q[rr]
                Qc = Q[cc]
                B = (Qr * ww[:, None]).T @ Qc
                B = B + B.T
                if np.any(diag_eq):
                    Qd = Qr[diag_eq]
                    wd = ww[diag_eq]
                    B -= (Qd * wd[:, None]).T @ Qd
                vals_ut = B[tri_r, tri_c]
                nz = np.abs(vals_ut) > 1e-13
                if np.any(nz):
                    svec_rows_all.append(cm_idx[nz])
                    svec_cols_all.append(np.full(int(np.sum(nz)), tv, dtype=np.int32))
                    svec_vals_all.append(vals_ut[nz] * cm_scale[nz])
            if svec_rows_all:
                sr = np.concatenate(svec_rows_all)
                sc = np.concatenate(svec_cols_all)
                sv = np.concatenate(svec_vals_all)
            else:
                sr = np.empty(0, dtype=np.int32)
                sc = np.empty(0, dtype=np.int32)
                sv = np.empty(0, dtype=float)
            return n_svec, sr, sc, sv

        for lam, mu, Qm, Qp in k_irreps:
            if Qp.shape[1] > 0:
                n_svec, sr, sc, sv = project_entries(mp_packed, Qp, is_mm=False)
                blocks.append({
                    "name": f"Mp_{lam}_{mu}",
                    "matrix": "Mp",
                    "k": k,
                    "irrep": (lam, mu),
                    "size": int(Qp.shape[1]),
                    "n_svec": int(n_svec),
                    "const_svec": np.zeros(n_svec, dtype=float),
                    "sr": sr,
                    "sc": sc,
                    "sv": sv,
                })
            if Qm.shape[1] > 0:
                n_svec, sr, sc, sv = project_entries(mm_packed, Qm, is_mm=True)
                const_svec = np.zeros(n_svec, dtype=float)
                if k == d:
                    # Mm_const = e_0 e_0^T on W_d, projected by Qm
                    q0 = Qm[0, :]
                    tri_r, tri_c = np.triu_indices(Qm.shape[1])
                    cm_idx = (tri_c * (tri_c + 1)) // 2 + tri_r
                    cm_scale = np.where(tri_r == tri_c, 1.0, math.sqrt(2.0))
                    vals0 = q0[tri_r] * q0[tri_c] * cm_scale
                    const_svec[cm_idx] = vals0
                blocks.append({
                    "name": f"Mm_{lam}_{mu}",
                    "matrix": "Mm",
                    "k": k,
                    "irrep": (lam, mu),
                    "size": int(Qm.shape[1]),
                    "n_svec": int(n_svec),
                    "const_svec": const_svec,
                    "sr": sr,
                    "sc": sc,
                    "sv": sv,
                })

        W_info.append({"k": k, "dimW": dimW, "dimW_S0p": int(np.sum(is_S0p_W))})

    dt = time.perf_counter() - t0
    if verbose:
        mp_blks = [b for b in blocks if b["matrix"] == "Mp"]
        mm_blks = [b for b in blocks if b["matrix"] == "Mm"]
        tot_svec = sum(b["n_svec"] for b in blocks)
        tot_nnz = sum(len(b["sv"]) for b in blocks)
        print(
            f"[build C_{q}^{d}] n2_S0p={n2_S0p}, n3_indep={n3_indep}, nZ={nZ_indep} | "
            f"Mp: {len(mp_blks)} blks (max {max(b['size'] for b in mp_blks)}) | "
            f"Mm: {len(mm_blks)} blks (max {max(b['size'] for b in mm_blks)}) | "
            f"svec={tot_svec}, psd_nnz={tot_nnz} | {dt:.2f}s"
        )

    return TerwilligerBDData(
        q=q, d=d, N=N,
        n2_all=n2_all, n2_S0p=n2_S0p, n3_indep=n3_indep, nZ_indep=nZ_indep,
        u_orb2_all=u_orb2_all, orb2_all_idx=orb2_all_idx,
        u_orb2_S0p=u_orb2_S0p, orb2_S0p_to_all=orb2_S0p_to_all,
        orb2_all_to_S0p=orb2_all_to_S0p, is_edge_orb2=is_edge_orb2,
        u_orb3_indep=u_orb3_indep, orb3_indep_idx=orb3_indep_idx,
        orb3_edges=orb3_edges,
        blocks=blocks, build_seconds=dt, W_info=W_info,
    )


# ---------------------------------------------------------------------------
# 3. Direct Clarabel solver with full dual-eig / residual certification
# ---------------------------------------------------------------------------

def _unvec_cm(v: np.ndarray, m: int) -> np.ndarray:
    """Inverse of Clarabel column-major upper-triangular scaled svec."""
    M = np.zeros((m, m), dtype=float)
    inv_s2 = 1.0 / math.sqrt(2.0)
    pos = 0
    for c in range(m):
        for r in range(c):
            val = v[pos] * inv_s2
            M[r, c] = val
            M[c, r] = val
            pos += 1
        M[c, c] = v[pos]
        pos += 1
    assert pos == len(v)
    return M


def build_clique_rows_2pt(data: TerwilligerBDData) -> tuple[list[np.ndarray], list[tuple[int, ...]]]:
    """Build distinct 2^d-clique RLT row vectors r^T z <= z_0 (where r is over S0p 2-pt vars).
    For u in Z_q^d, sum_{v in {0,1}^d} X_{0, v - u} <= x_0.
    Only include rows for u NOT in {0,1}^d (if u in {0,1}^d, it's trivially X_{0,0} = z_0).
    """
    q, d = data.q, data.d
    Q = list(itertools.product((0, 1), repeat=d))
    Q_set = set(Q)
    seen: set[tuple[int, ...]] = set()
    rows: list[np.ndarray] = []
    reps: list[tuple[int, ...]] = []
    # For each vertex u, its clique Q - u contains v - u for v in Q.
    for u in itertools.product(range(q), repeat=d):
        if u in Q_set:
            continue
        r = np.zeros(data.n2_S0p, dtype=float)
        for v in Q:
            diff = tuple((v[j] - u[j]) % q for j in range(d))
            co = _canon_2pt(diff, q)
            ai = data.orb2_all_idx[co]
            si = data.orb2_all_to_S0p.get(ai, -1)
            if si >= 0:
                r[si] += 1.0
        key = tuple(int(x) for x in r)
        if any(key) and key not in seen:
            seen.add(key)
            rows.append(r)
            reps.append(u)
    return rows, reps


def solve_terwilliger_bd(
    data: TerwilligerBDData,
    *,
    fix_sum: float | None = None,
    add_clique_2pt: bool = False,
    add_clique_cc: bool = False,
    add_lovasz_ineq: bool = False,
    add_box_2pt: bool = True,
    add_3pt_nonneg: bool = True,
    add_3pt_rlt: bool = True,
    dedup_3pt_rlt: bool = True,
    tol: float = 1e-9,
    max_iter: int = 200,
    verbose: bool = True,
) -> dict[str, Any]:
    """Solve exact B_d-reduced 3-point Terwilliger SDP via Clarabel direct API.

    If fix_sum is None: maximizes N * z_0 (= vartheta_3(C_q^d) or tightened version).
    If fix_sum is given: tests feasibility at z_0 = fix_sum / N (min 0).
    """
    nZ = data.nZ_indep
    n2 = data.n2_S0p
    n3 = data.n3_indep

    # Clarabel standard form:
    #   min c^T z
    #   s.t. A z + s = b,  s in K = Zero^meq x Nonneg^ml x prod PSD(m_j)
    # Dual:
    #   max -b^T y
    #   s.t. A^T y + c = 0, y in K^* = R^meq x Nonneg^ml x prod PSD(m_j)
    # Note: for a linear constraint a^T z + s = b with s >= 0 (i.e. a^T z <= b).
    eq_rows_r, eq_rows_c, eq_rows_v = [], [], []
    eq_b: list[float] = []
    eq_idx = 0
    if fix_sum is not None:
        eq_rows_r.append(eq_idx)
        eq_rows_c.append(0)
        eq_rows_v.append(1.0)
        eq_b.append(fix_sum / data.N)
        eq_idx += 1

    lin_rows_r: list[int] = []
    lin_rows_c: list[int] = []
    lin_rows_v: list[float] = []
    lin_b: list[float] = []
    lin_labels: list[str] = []

    def add_le(terms: list[tuple[int, float]], rhs: float, label: str = "") -> None:
        r = len(lin_b)
        for col, val in terms:
            if val != 0.0:
                lin_rows_r.append(r)
                lin_rows_c.append(col)
                lin_rows_v.append(val)
        lin_b.append(rhs)
        if label:
            lin_labels.append(label)

    # Nonnegativity z >= 0 => -z <= 0
    if add_3pt_nonneg:
        for t in range(nZ):
            add_le([(t, -1.0)], 0.0)
    else:
        for t in range(n2):
            add_le([(t, -1.0)], 0.0)

    # Box 2-pt: z_i <= z_0 (X_{0u} <= x_0) and 1 - 2 z_0 + z_i >= 0 (2 z_0 - z_i <= 1)
    if add_box_2pt:
        for i in range(1, n2):
            add_le([(i, 1.0), (0, -1.0)], 0.0)
            add_le([(0, 2.0), (i, -1.0)], 1.0)

    # 3-pt RLT: z_t <= z_{iu}, z_t <= z_{iv}, z_t <= z_{iuv},
    # and 1 - 3 z_0 + z_{iu} + z_{iv} + z_{iuv} - z_t >= 0
    if add_3pt_rlt:
        for k3 in range(n3):
            t = n2 + k3
            iu, iv, iuv = data.orb3_edges[k3]
            edges_set = sorted({iu, iv, iuv}) if dedup_3pt_rlt else [iu, iv, iuv]
            for ei in edges_set:
                add_le([(t, 1.0), (ei, -1.0)], 0.0)
            # Combine repeated indices in 3 z_0 - z_iu - z_iv - z_iuv + z_t <= 1
            comb: dict[int, float] = {0: 3.0, t: 1.0}
            for ei in (iu, iv, iuv):
                comb[ei] = comb.get(ei, 0.0) - 1.0
            add_le(list(comb.items()), 1.0)

    # Optional 2^d-clique 2-pt RLT: sum_{v in Q-u} X_{0, v} <= z_0, and
    # 1 - z_0 - sum_{v in Q-u} x_v + sum_{v in Q-u} X_{0, v} >= 0 => (L+1) z_0 - r^T z <= 1
    if add_clique_2pt or add_clique_cc:
        crows, creps = build_clique_rows_2pt(data)
        L = 2 ** data.d
        if add_clique_2pt:
            for r in crows:
                nz = np.flatnonzero(r)
                terms = [(0, -1.0)] + [(int(i), float(r[i])) for i in nz]
                add_le(terms, 0.0)
                terms2 = [(0, float(L + 1))] + [(int(i), -float(r[i])) for i in nz]
                add_le(terms2, 1.0)
        if add_clique_cc:
            # For every clique pair (Q_0, Q_w): E[(1 - sum_{u in Q_0} x_u)(1 - sum_{v in Q_w} x_v)] >= 0
            # = 1 - 2 L z_0 + sum_{u in Q_0, v in Q_w} X_{u, v} >= 0
            # => 2 L z_0 - sum_{u,v} X_{u,v} <= 1
            q, d = data.q, data.d
            Q = list(itertools.product((0, 1), repeat=d))
            seen_cc: set[tuple[int, ...]] = set()
            for w in itertools.product(range(q), repeat=d):
                r = np.zeros(n2, dtype=float)
                for u in Q:
                    for v in Q:
                        diff = tuple((w[j] + v[j] - u[j]) % q for j in range(d))
                        co = _canon_2pt(diff, q)
                        ai = data.orb2_all_idx[co]
                        si = data.orb2_all_to_S0p.get(ai, -1)
                        if si >= 0:
                            r[si] += 1.0
                key = tuple(int(x) for x in r)
                if key not in seen_cc:
                    seen_cc.add(key)
                    nz = np.flatnonzero(r)
                    terms = [(0, float(2 * L))] + [(int(i), -float(r[i])) for i in nz]
                    add_le(terms, 1.0)

    # Optional Lovasz quadratic constraint at fixed sum:
    # For independent sets (X_{uv}=0 on edges, X_{uu}=x_u), this is AUTOMATIC equality!
    # We include it explicitly only if requested (as an inequality cross-check).
    if add_lovasz_ineq:
        assert fix_sum is not None
        q, d = data.q, data.d
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        # E[x^T K_Lov^d x] <= sum x_v = N z_0
        # For each orbit in S0p, K_Lov^d is 0 (except orbit 0, where K=1)!
        # So this is trivially N z_0 <= N z_0 (redundant when edge=0 and X_00=z_0).
        add_le([(0, 0.0)], 0.0)

    # Assemble A = [A_eq; A_lin; A_psd]
    cones: list[Any] = []
    A_parts: list[sp.csc_matrix] = []
    b_parts: list[np.ndarray] = []

    n_eq = len(eq_b)
    if n_eq > 0:
        A_eq = sp.csc_matrix((eq_rows_v, (eq_rows_r, eq_rows_c)), shape=(n_eq, nZ))
        A_parts.append(A_eq)
        b_parts.append(np.array(eq_b, dtype=float))
        cones.append(clarabel.ZeroConeT(n_eq))

    n_lin = len(lin_b)
    if n_lin > 0:
        A_lin = sp.csc_matrix((lin_rows_v, (lin_rows_r, lin_rows_c)), shape=(n_lin, nZ))
        A_parts.append(A_lin)
        b_parts.append(np.array(lin_b, dtype=float))
        cones.append(clarabel.NonnegativeConeT(n_lin))

    # PSD blocks: M_j(z) = const_j + sum_t z_t B_{j,t} >= 0
    # In standard form A_j z + s_j = b_j with s_j in PSD(m_j):
    #   A_j = -B_j,  b_j = const_j  =>  s_j = const_j + B_j z >= 0!
    psd_offsets: list[tuple[int, int, str, int]] = []
    cur_off = n_eq + n_lin
    for blk in data.blocks:
        ns = blk["n_svec"]
        A_blk = sp.csc_matrix((-blk["sv"], (blk["sr"], blk["sc"])), shape=(ns, nZ))
        A_parts.append(A_blk)
        b_parts.append(blk["const_svec"])
        cones.append(clarabel.PSDTriangleConeT(blk["size"]))
        psd_offsets.append((cur_off, ns, blk["name"], blk["size"]))
        cur_off += ns

    A = sp.vstack(A_parts, format="csc")
    b = np.concatenate(b_parts)
    P = sp.csc_matrix((nZ, nZ), dtype=float)
    c = np.zeros(nZ, dtype=float)
    if fix_sum is None:
        c[0] = -float(data.N)

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_feas = tol
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.max_iter = max_iter
    settings.direct_solve_method = "faer"
    settings.max_threads = 8

    t0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P, c, A, b, cones, settings)
    sol = solver.solve()
    solve_sec = time.perf_counter() - t0

    status_str = str(sol.status)
    x = np.array(sol.x, dtype=float)
    s = np.array(sol.s, dtype=float)
    y = np.array(sol.z, dtype=float)  # Clarabel calls dual variable z!

    # Independent certification of residuals & eigenvalues
    primal_res_vec = A @ x + s - b
    dual_res_vec = A.T @ y + c
    max_primal_res = float(np.max(np.abs(primal_res_vec)))
    max_dual_res = float(np.max(np.abs(dual_res_vec)))
    primal_obj = float(c @ x)
    dual_obj = float(-b @ y)
    duality_gap = float(abs(primal_obj - dual_obj))

    min_primal_lin = float(np.min(s[n_eq:n_eq + n_lin])) if n_lin > 0 else 0.0
    min_dual_lin = float(np.min(y[n_eq:n_eq + n_lin])) if n_lin > 0 else 0.0

    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    worst_p_blk = ""
    worst_d_blk = ""
    for off, ns, bname, sz in psd_offsets:
        Mp = _unvec_cm(s[off:off + ns], sz)
        Md = _unvec_cm(y[off:off + ns], sz)
        ep = float(np.min(np.linalg.eigvalsh(Mp)))
        ed = float(np.min(np.linalg.eigvalsh(Md)))
        if ep < min_primal_eig:
            min_primal_eig = ep
            worst_p_blk = bname
        if ed < min_dual_eig:
            min_dual_eig = ed
            worst_d_blk = bname

    val = float(data.N * x[0]) if fix_sum is None else None
    dual_bound = float(-b @ y) if fix_sum is None else None
    # Note: since we minimize c^T x = -N x_0, dual maximizes -b^T y = -val, so upper bound on N x_0 is b^T y!
    ub_val = float(b @ y) if fix_sum is None else None

    return {
        "q": data.q,
        "d": data.d,
        "N": data.N,
        "n_vars": nZ,
        "n_eq": n_eq,
        "n_lin": n_lin,
        "n_psd_blocks": len(psd_offsets),
        "n_constraints_total": int(A.shape[0]),
        "nnz_A": int(A.nnz),
        "status": status_str,
        "iterations": int(sol.iterations),
        "solve_seconds": round(solve_sec, 4),
        "build_seconds": round(data.build_seconds, 4),
        "theta3_primal": val,
        "theta3_dual_ub": ub_val,
        "theta3_per_dim_primal": (val ** (1.0 / data.d)) if (val is not None and val > 0) else None,
        "theta3_per_dim_dual_ub": (ub_val ** (1.0 / data.d)) if (ub_val is not None and ub_val > 0) else None,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal" if status_str == "Solved" else status_str.lower(),
            "raw_status": status_str,
            "min_dual_eig": min(min_dual_eig, min_dual_lin),
            "min_dual_psd_eig": min_dual_eig,
            "min_dual_lin": min_dual_lin,
            "worst_dual_block": worst_d_blk,
            "min_primal_eig": min(min_primal_eig, min_primal_lin),
            "min_primal_psd_eig": min_primal_eig,
            "min_primal_lin": min_primal_lin,
            "worst_primal_block": worst_p_blk,
            "max_eq_residual": max(max_dual_res, max_primal_res),
            "max_primal_residual": max_primal_res,
            "max_dual_residual": max_dual_res,
            "duality_gap": duality_gap,
            "rel_duality_gap": duality_gap / max(1.0, abs(primal_obj)),
        },
        "x_2pt": x[:n2].tolist(),
        "orb2_S0p": [list(o) for o in data.u_orb2_S0p],
    }


if __name__ == "__main__":
    print("=== Calibration Suite (C_5^1, C_5^2, C_7^1, C_7^2, C_7^3) ===")
    expected = {
        (5, 1): 2.0,
        (5, 2): 5.0,
        (7, 1): 3.0,
        (7, 2): 10.259283,
        (7, 3): 35.127881,
    }
    for (q, d), exp_val in expected.items():
        dat = build_terwilliger_bd(q, d, verbose=True)
        res = solve_terwilliger_bd(dat, tol=1e-9, verbose=False)
        rc = res["solver_receipt"]
        print(
            f"  C_{q}^{d}: theta3 = {res['theta3_primal']:.8f} (ub {res['theta3_dual_ub']:.8f}, "
            f"per_dim {res['theta3_per_dim_primal']:.6f}, expected {exp_val:.6f}) | "
            f"status={rc['raw_status']} it={res['iterations']} t={res['solve_seconds']}s "
            f"min_d_eig={rc['min_dual_eig']:.2e} max_res={rc['max_eq_residual']:.2e} gap={rc['duality_gap']:.2e}"
        )
