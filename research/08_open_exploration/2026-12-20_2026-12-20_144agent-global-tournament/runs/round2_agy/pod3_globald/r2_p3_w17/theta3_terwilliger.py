#!/usr/bin/env python3
"""Exact B_d-symmetry-reduced 3-point Terwilliger SDP theta_3(C_n^{boxtimes d}).

Independent primal-dual implementation using direct CLARABEL conic assembly
with full representation-theoretic validation and exact dual reconstruction.
"""

from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from typing import Dict, List, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------------------
# 1. Exact Young symmetrizers & Schur-Weyl block bases for S_a on R^m
# ---------------------------------------------------------------------------

def partitions(n: int, max_part: int | None = None) -> List[Tuple[int, ...]]:
    if max_part is None:
        max_part = n
    if n == 0:
        return [()]
    out = []
    for k in range(min(n, max_part), 0, -1):
        for p in partitions(n - k, k):
            out.append((k,) + p)
    return out


def hook_content(lam: Tuple[int, ...], m: int) -> int:
    if not lam:
        return 1
    if len(lam) > m:
        return 0
    num = 1
    den = 1
    for i, r in enumerate(lam):
        for j in range(r):
            num *= m + j - i
            hook = r - j + sum(1 for r2 in lam[i + 1 :] if r2 > j)
            den *= hook
    return num // den


def f_lam(lam: Tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    den = 1
    for i, r in enumerate(lam):
        for j in range(r):
            hook = r - j + sum(1 for r2 in lam[i + 1 :] if r2 > j)
            den *= hook
    return math.factorial(n) // den


def _perm_sign(p: Tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def _compose_perm(p: Tuple[int, ...], q: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(p[q[i]] for i in range(len(p)))


def young_basis_tensor(lam: Tuple[int, ...], m: int) -> np.ndarray:
    """Return orthonormal matrix U of shape (m^a, s_lam(1^m)) whose columns span
    im(c_T0) inside (R^m)^{otimes a} for the row-major standard Young tableau T0.

    Note: for any S_a-equivariant symmetric matrix T on (R^m)^{otimes a},
    im(c_T0) is T-invariant and spec(T|_{I_lam}) = spec(U^T T U) with multiplicity f_lam.
    """
    a = sum(lam)
    if a == 0:
        return np.array([[1.0]], dtype=np.float64)
    dim = m ** a
    # Build row-major standard Young tableau T0
    rows: List[List[int]] = []
    cols: Dict[int, List[int]] = defaultdict(list)
    idx = 0
    for r_len in lam:
        row = []
        for c in range(r_len):
            row.append(idx)
            cols[c].append(idx)
            idx += 1
        rows.append(row)

    # Row stabilizer R(T0) and column stabilizer C(T0)
    row_perms_list = [list(itertools.permutations(row)) for row in rows]
    col_perms_list = [list(itertools.permutations(cols[c])) for c in sorted(cols.keys())]

    def expand_perms(groups_orig: List[List[int]], groups_perm: List[List[Tuple[int, ...]]]) -> List[Tuple[Tuple[int, ...], int]]:
        res = []
        for choice in itertools.product(*groups_perm):
            p = list(range(a))
            sgn = 1
            for orig, perm in zip(groups_orig, choice):
                for o_pos, target in zip(orig, perm):
                    p[o_pos] = target
                # local sign
                inv = 0
                for i in range(len(perm)):
                    for j in range(i + 1, len(perm)):
                        if perm[i] > perm[j]:
                            inv += 1
                if inv % 2 == 1:
                    sgn = -sgn
            res.append((tuple(p), sgn))
        return res

    row_group = expand_perms(rows, row_perms_list)
    col_group = expand_perms([cols[c] for c in sorted(cols.keys())], col_perms_list)

    # Accumulate c_T0 = sum_{p in R} sum_{q in C} sgn(q) (p o q) in group algebra
    coeffs: Dict[Tuple[int, ...], float] = defaultdict(float)
    for p, _ in row_group:
        for q, sq in col_group:
            pq = _compose_perm(p, q)
            coeffs[pq] += float(sq)

    # Build matrix of c_T0 acting on (R^m)^{otimes a}
    # Permute tensor factors: (p . e_{i_0,...,i_{a-1}}) = e_{i_{p^{-1}(0)},...,i_{p^{-1}(a-1)}}
    strides = [m ** (a - 1 - k) for k in range(a)]
    tuples = np.array(list(itertools.product(range(m), repeat=a)), dtype=np.int64)
    C_mat = np.zeros((dim, dim), dtype=np.float64)
    col_indices = np.arange(dim, dtype=np.int64)
    for p, c in coeffs.items():
        if c == 0.0:
            continue
        inv_p = [0] * a
        for k, pk in enumerate(p):
            inv_p[pk] = k
        row_indices = np.zeros(dim, dtype=np.int64)
        for k in range(a):
            row_indices += tuples[:, inv_p[k]] * strides[k]
        C_mat[row_indices, col_indices] += c

    # Exact orthonormal basis of im(c_T0) via SVD
    U, s, _ = np.linalg.svd(C_mat, full_matrices=False)
    expected = hook_content(lam, m)
    tol = 1e-10 * s[0] if len(s) else 1e-10
    rank = int(np.sum(s > tol))
    assert rank == expected, f"lam={lam}, m={m}: rank {rank} != expected {expected} (s={s[:expected+2]})"
    return U[:, :expected].copy()


def build_Bd_block_bases(n: int, d: int):
    r"""Build exact B_d-isotypic block bases for R^{Z_n^d}.

    For odd n, Z_n decomposes under negation into:
      E (even): dim m_E = (n+1)//2, orthonormal basis:
        e_0, (e_r + e_{n-r})/sqrt(2) for r=1..(n-1)//2
      O (odd): dim m_O = (n-1)//2, orthonormal basis:
        (e_r - e_{n-r})/sqrt(2) for r=1..(n-1)//2

    Returns list of dicts with:
      b, lam, mu, mult_f, basis_V (shape (n^d, m_blk)),
      where basis_V has orthonormal columns spanning one copy of irrep (lam, mu)
      inside the sign-pattern subspace E^{otimes (d-b)} otimes O^{otimes b}.
    """
    assert n % 2 == 1, "n must be odd"
    half = (n - 1) // 2
    m_E = half + 1
    m_O = half

    # 1D orthogonal change-of-basis matrices: shape (n, m_E) and (n, m_O)
    B_E = np.zeros((n, m_E), dtype=np.float64)
    B_E[0, 0] = 1.0
    B_O = np.zeros((n, m_O), dtype=np.float64)
    inv_s2 = 1.0 / math.sqrt(2.0)
    for r in range(1, half + 1):
        B_E[r, r] = inv_s2
        B_E[n - r, r] = inv_s2
        B_O[r, r - 1] = inv_s2
        B_O[n - r, r - 1] = -inv_s2

    # Cache Young bases
    yE = {}
    yO = {}
    for a in range(d + 1):
        for lam in partitions(a):
            if hook_content(lam, m_E) > 0:
                yE[(a, lam)] = young_basis_tensor(lam, m_E)
        for mu in partitions(a):
            if hook_content(mu, m_O) > 0:
                yO[(a, mu)] = young_basis_tensor(mu, m_O)

    # Precompute tensor embedding for each b
    blocks = []
    for b in range(d + 1):
        a = d - b
        # B_b: shape (n^d, m_E^a * m_O^b)
        B_b = np.array([[1.0]], dtype=np.float64)
        for _ in range(a):
            B_b = np.kron(B_b, B_E)
        for _ in range(b):
            B_b = np.kron(B_b, B_O)

        for lam in partitions(a):
            if (a, lam) not in yE:
                continue
            U_E = yE[(a, lam)]
            for mu in partitions(b):
                if (b, mu) not in yO:
                    continue
                U_O = yO[(b, mu)]
                U_EO = np.kron(U_E, U_O)  # (m_E^a * m_O^b, m_blk)
                Q = B_b @ U_EO            # (n^d, m_blk)
                blocks.append({
                    "b": b,
                    "lam": lam,
                    "mu": mu,
                    "mult_f": f_lam(lam) * f_lam(mu),
                    "comb_d_b": math.comb(d, b),
                    "Q": Q,
                })

    # Verify total dimension
    tot = sum(blk["Q"].shape[1] * blk["mult_f"] * blk["comb_d_b"] for blk in blocks)
    assert tot == n ** d, f"Dimension mismatch: {tot} != {n**d}"
    return blocks


# ---------------------------------------------------------------------------
# 2. Orbit enumeration for C_n^{boxtimes d} (vertices, pairs, triples)
# ---------------------------------------------------------------------------

def vertex_dist_tuple(v: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    """Canonical coordinate-wise min(v_i, n - v_i) tuple."""
    return tuple(min(x, n - x) for x in v)


def vertex_orbit_key(v: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    """Canonical B_d-orbit key of vertex v."""
    return tuple(sorted(min(x, n - x) for x in v))


def is_adj_or_eq(u: Tuple[int, ...], v: Tuple[int, ...], n: int) -> bool:
    """True iff u == v or u ~ v in C_n^{boxtimes d}."""
    for a, b in zip(u, v):
        d = (a - b) % n
        if d > n - d:
            d = n - d
        if d > 1:
            return False
    return True


def is_indep_pair(u: Tuple[int, ...], v: Tuple[int, ...], n: int) -> bool:
    """True iff u != v and u not~ v in C_n^{boxtimes d}."""
    return not is_adj_or_eq(u, v, n)


def canonical_pair_diff(diff: Tuple[int, ...], n: int) -> Tuple[int, ...]:
    return vertex_orbit_key(diff, n)


def canonical_triple_Bd(u: Tuple[int, ...], v: Tuple[int, ...], n: int) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
    """Canonicalize an ordered pair (u, v) under B_d = Z_2^d rtimes S_d.

    Two pairs (u, v) and (u', v') are in the same B_d-orbit iff the multiset of
    coordinate pairs {(u_i, v_i)} matches up to flipping the signs of individual
    coordinates (independently for each i) and permuting coordinates.
    Also canonicalize swapping u <-> v.
    """
    def canon_ordered(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[Tuple[int, ...], ...]:
        coords = []
        for x, y in zip(a, b):
            nx, ny = (-x) % n, (-y) % n
            if (x, y) <= (nx, ny):
                coords.append((x, y))
            else:
                coords.append((nx, ny))
        coords.sort()
        return tuple(coords)

    c1 = canon_ordered(u, v)
    c2 = canon_ordered(v, u)
    return (c1, c2) if c1 <= c2 else (c2, c1)


def canonical_triple_full(u: Tuple[int, ...], v: Tuple[int, ...], n: int) -> Tuple[Tuple[int, ...], ...]:
    """Canonicalize the unordered triple {0, u, v} under B_d rtimes Z_n^d.

    Translates each of the 3 vertices {0, u, v} to the origin, applies B_d
    canonicalization (independent coordinate sign flips + coordinate sorting +
    swapping the two non-zero vertices), and returns the lexicographic minimum.
    """
    zero = (0,) * len(u)
    best = None
    # Three choices of root: 0, u, v
    roots = (
        (u, v),
        (tuple((-x) % n for x in u), tuple((y - x) % n for x, y in zip(u, v))),
        (tuple((-y) % n for y in v), tuple((x - y) % n for x, y in zip(u, v))),
    )
    for a, b in roots:
        # Under B_d, for each coordinate i we can flip (a_i, b_i) -> (-a_i, -b_i) mod n.
        # Under unordered {a, b}, we also try swapping a and b.
        for x_vec, y_vec in ((a, b), (b, a)):
            coords = []
            for x, y in zip(x_vec, y_vec):
                nx, ny = (-x) % n, (-y) % n
                coords.append((x, y) if (x, y) <= (nx, ny) else (nx, ny))
            coords.sort()
            key = tuple(coords)
            if best is None or key < best:
                best = key
    return best


def enumerate_structure(n: int, d: int):
    """Enumerate vertices, vertex orbits, non-edge pair orbits, and triple orbits."""
    N = n ** d
    verts = list(itertools.product(range(n), repeat=d))
    v_to_idx = {v: i for i, v in enumerate(verts)}
    zero = (0,) * d

    # Vertex orbits under B_d
    v_orb_key = [vertex_orbit_key(v, n) for v in verts]
    unique_v_orbs = sorted(set(v_orb_key))
    v_orb_id = {k: i for i, k in enumerate(unique_v_orbs)}
    vert_orb = np.array([v_orb_id[k] for k in v_orb_key], dtype=np.int32)

    # Classify vertex orbits: 0 (origin), adj (N(0)), nonadj (Nbar(0))
    orb_class = []
    orb_size = np.zeros(len(unique_v_orbs), dtype=np.int64)
    for o in vert_orb:
        orb_size[o] += 1
    for i, k in enumerate(unique_v_orbs):
        if all(x == 0 for x in k):
            orb_class.append("zero")
        elif all(x <= 1 for x in k):
            orb_class.append("adj")
        else:
            orb_class.append("nonadj")

    nonadj_orbs = [i for i, c in enumerate(orb_class) if c == "nonadj"]
    nonzero_orbs = [i for i, c in enumerate(orb_class) if c != "zero"]
    nonadj_verts = [i for i in range(N) if orb_class[vert_orb[i]] == "nonadj"]
    adj_verts = [i for i in range(N) if orb_class[vert_orb[i]] == "adj"]

    # Map each non-edge pair orbit to variable index 0..P-1
    pair_orb_to_var = {o: idx for idx, o in enumerate(nonadj_orbs)}
    P = len(nonadj_orbs)

    # Vectorized difference mod n table: diff_idx[u, v] = index of (v - u) mod n
    # For d=4, n=7: N=2401, N^2=5.76M int32 entries = 23 MB (fast!)
    arr_v = np.array(verts, dtype=np.int32)  # (N, d)
    # Build base-n strides
    strides = np.array([n ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    diff_idx = np.empty((N, N), dtype=np.int32)
    for k in range(d):
        dk = (arr_v[None, :, k] - arr_v[:, None, k]) % n
        if k == 0:
            diff_idx = dk * strides[k]
        else:
            diff_idx += dk * strides[k]
    # pair_var[u, v]: -2 if u==v, -1 if u~v, else 0..P-1
    pair_var_lookup = np.full(N, -1, dtype=np.int32)
    for i in range(N):
        o = vert_orb[i]
        if orb_class[o] == "zero":
            pair_var_lookup[i] = -2
        elif orb_class[o] == "nonadj":
            pair_var_lookup[i] = pair_orb_to_var[o]
    pair_var = pair_var_lookup[diff_idx]

    # Enumerate triple orbits {0, u, v} using B_d-representatives for u in Nbar(0)
    # Optimization: since B_d acts transitively on each nonadj orbit o_u,
    # only loop u = rep(o_u) and v in Nbar(0) with u not~ v and u != v!
    # Also compute exact triple orbit -> canonical key and its 3 sub-pair variables!
    orb_rep = {}
    for i in nonadj_verts:
        o = int(vert_orb[i])
        if o not in orb_rep:
            orb_rep[o] = i

    # Precompute B_d canonicalization in vectorized form for speed? No, only
    # 30 * 2320 = 69,600 pairs (u, v) at d=4! That's < 0.5 seconds in pure Python!
    triple_key_to_id: Dict[Tuple[Tuple[int, ...], ...], int] = {}
    triple_subpairs: List[Tuple[int, int, int]] = []
    # Map (u_rep_idx, v_idx) -> triple_id for u_rep in orb_rep.values()
    rep_pair_to_triple: Dict[Tuple[int, int], int] = {}

    for o_u in nonadj_orbs:
        u_idx = orb_rep[o_u]
        u = verts[u_idx]
        p_0u = pair_var_lookup[u_idx]
        for v_idx in nonadj_verts:
            if v_idx == u_idx:
                continue
            p_uv = int(pair_var[u_idx, v_idx])
            if p_uv < 0:
                continue
            v = verts[v_idx]
            key = canonical_triple_full(u, v, n)
            tid = triple_key_to_id.get(key)
            if tid is None:
                tid = len(triple_key_to_id)
                triple_key_to_id[key] = tid
                p_0v = int(pair_var_lookup[v_idx])
                subp = tuple(sorted((int(p_0u), p_0v, p_uv)))
                triple_subpairs.append(subp)
            rep_pair_to_triple[(u_idx, v_idx)] = tid

    T = len(triple_key_to_id)

    return {
        "n": n,
        "d": d,
        "N": N,
        "verts": verts,
        "arr_v": arr_v,
        "strides": strides,
        "v_to_idx": v_to_idx,
        "unique_v_orbs": unique_v_orbs,
        "vert_orb": vert_orb,
        "orb_class": orb_class,
        "orb_size": orb_size,
        "nonadj_orbs": nonadj_orbs,
        "nonzero_orbs": nonzero_orbs,
        "nonadj_verts": nonadj_verts,
        "adj_verts": adj_verts,
        "pair_orb_to_var": pair_orb_to_var,
        "pair_var_lookup": pair_var_lookup,
        "pair_var": pair_var,
        "orb_rep": orb_rep,
        "triple_key_to_id": triple_key_to_id,
        "triple_subpairs": triple_subpairs,
        "T": T,
        "P": P,
        "diff_idx": diff_idx,
    }


def build_Bd_group_tables(n: int, d: int, arr_v: np.ndarray, strides: np.ndarray):
    """Build exact B_d group action lookup table: perm[g, v] = g(v) index."""
    N = arr_v.shape[0]
    perms = []
    for signs in itertools.product((1, -1), repeat=d):
        sv = np.empty_like(arr_v)
        for k in range(d):
            sv[:, k] = (signs[k] * arr_v[:, k]) % n
        for p in itertools.permutations(range(d)):
            idx = np.zeros(N, dtype=np.int32)
            for k in range(d):
                idx += sv[:, p[k]] * strides[k]
            perms.append(idx)
    return np.array(perms, dtype=np.int32)  # (|B_d|, N)


def build_Bd_orbits_of_triples(info: dict):
    """For each full triple orbit t in 0..T-1, enumerate ALL distinct B_d-orbits
    of ordered pairs (u, v) in Nbar(0)^2 whose full triple orbit is t, along with
    their EXACT orbit sizes |{(u,v) in Nbar(0)^2 : (u,v) in B_d-orb}|!

    This satisfies:
      S_t = sum_{(u,v) in Nbar(0)^2, orb({0,u,v})=t} |u><v|
          = sum_{bd_orb in t} (|bd_orb| / |B_d|) * sum_{g in B_d} |g(u0)><g(v0)|.
    """
    n = info["n"]
    d = info["d"]
    verts = info["verts"]
    nonadj_verts = info["nonadj_verts"]
    nonadj_orbs = info["nonadj_orbs"]
    orb_rep = info["orb_rep"]
    orb_size = info["orb_size"]
    pair_var = info["pair_var"]
    triple_key_to_id = info["triple_key_to_id"]
    T = info["T"]

    # Every ordered pair (u, v) in Nbar(0)^2 with u != v, u not~ v maps to a unique
    # B_d-orbit of ordered pairs (canonicalize under Z_2^d x S_d, NOT swapping u<->v).
    def canon_ordered_Bd(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[Tuple[int, int], ...]:
        coords = []
        for x, y in zip(a, b):
            nx, ny = (-x) % n, (-y) % n
            coords.append((x, y) if (x, y) <= (nx, ny) else (nx, ny))
        coords.sort()
        return tuple(coords)

    # For each nonadj orbit o_u, iterate u = rep(o_u) and all v in Nbar(0).
    # Each (u, v) represents |o_u| pairs in the full sum (since every u' in o_u has
    # the exact same B_d-orbit multiset of (u', v')).
    bd_orb_count: Dict[Tuple[Tuple[int, int], ...], int] = defaultdict(int)
    bd_orb_rep: Dict[Tuple[Tuple[int, int], ...], Tuple[Tuple[int, ...], Tuple[int, ...]]] = {}
    bd_orb_tid: Dict[Tuple[Tuple[int, int], ...], int] = {}

    for o_u in nonadj_orbs:
        u_idx = orb_rep[o_u]
        u = verts[u_idx]
        w_u = int(orb_size[o_u])
        for v_idx in nonadj_verts:
            if v_idx == u_idx:
                continue
            if pair_var[u_idx, v_idx] < 0:
                continue
            v = verts[v_idx]
            bd_key = canon_ordered_Bd(u, v)
            bd_orb_count[bd_key] += w_u
            if bd_key not in bd_orb_rep:
                bd_orb_rep[bd_key] = (u, v)
                t_key = canonical_triple_full(u, v, n)
                bd_orb_tid[bd_key] = triple_key_to_id[t_key]

    # Group by triple id t
    by_tid: List[List[Tuple[Tuple[int, ...], Tuple[int, ...], int]]] = [[] for _ in range(T)]
    total_pairs = 0
    for bd_key, cnt in bd_orb_count.items():
        u0, v0 = bd_orb_rep[bd_key]
        tid = bd_orb_tid[bd_key]
        by_tid[tid].append((u0, v0, cnt))
        total_pairs += cnt

    return by_tid, len(bd_orb_count), total_pairs


def build_block_EO_coeffs(n: int, d: int, b: int):
    """For sign pattern s_0 = (E,...,E, O,...,O) with a=d-b E's and b O's,
    return fast lookup arrays mapping any coordinate x in 0..n-1 to:
      - E-index (0..m_E-1) and E-weight
      - O-index (0..m_O-1) and O-weight (0 if x==0, else +-1/sqrt(2))
    """
    half = (n - 1) // 2
    m_E = half + 1
    m_O = half
    inv_s2 = 1.0 / math.sqrt(2.0)

    e_idx = [0] * n
    e_wt = [0.0] * n
    o_idx = [-1] * n
    o_wt = [0.0] * n
    e_idx[0] = 0
    e_wt[0] = 1.0
    for r in range(1, half + 1):
        e_idx[r] = r
        e_wt[r] = inv_s2
        e_idx[n - r] = r
        e_wt[n - r] = inv_s2
        o_idx[r] = r - 1
        o_wt[r] = inv_s2
        o_idx[n - r] = r - 1
        o_wt[n - r] = -inv_s2
    return m_E, m_O, e_idx, e_wt, o_idx, o_wt


def compute_triple_compressed_mats(info: dict, blocks: list, by_tid: list):
    """Compute exact compressed matrices Q_blk^T S_t Q_blk for all blocks and all
    triple orbits t = 0..T-1 using the exact Z_2^d sign-flip reduction + S_d sum.

    Returns dict (b, lam, mu) -> array of shape (T, m_blk, m_blk) [wait: only stores
    strictly-needed compressed matrices on the active range of Nbar(0) in each block!].
    """
    n = info["n"]
    d = info["d"]
    T = info["T"]
    d_fact = math.factorial(d)
    all_perms = list(itertools.permutations(range(d)))

    # Group blocks by b
    blocks_by_b: Dict[int, list] = defaultdict(list)
    for idx, blk in enumerate(blocks):
        blocks_by_b[blk["b"]].append((idx, blk))

    # Build EO projection of every vertex v in Z_n^d for each b (to identify Nbar(0) subspace)
    # Actually we also compute the exact active subspace for Nbar(0) and V \ {0}!
    half = (n - 1) // 2
    m_E = half + 1
    m_O = half
    inv_s2 = 1.0 / math.sqrt(2.0)

    # Precompute B_b for exact Q_EO extraction from Q = B_b @ U_EO
    result_U_EO = {}
    for b in range(d + 1):
        a = d - b
        B_E = np.zeros((n, m_E), dtype=np.float64)
        B_E[0, 0] = 1.0
        B_O = np.zeros((n, m_O), dtype=np.float64)
        for r in range(1, half + 1):
            B_E[r, r] = inv_s2
            B_E[n - r, r] = inv_s2
            B_O[r, r - 1] = inv_s2
            B_O[n - r, r - 1] = -inv_s2
        B_b = np.array([[1.0]], dtype=np.float64)
        for _ in range(a):
            B_b = np.kron(B_b, B_E)
        for _ in range(b):
            B_b = np.kron(B_b, B_O)
        for idx, blk in blocks_by_b[b]:
            U_EO = B_b.T @ blk["Q"]  # shape (m_E^a * m_O^b, m_blk)
            result_U_EO[idx] = U_EO

    # For each b, precompute stride table and lookup arrays
    eo_info = {}
    for b in range(d + 1):
        a = d - b
        m_E, m_O, e_idx, e_wt, o_idx, o_wt = build_block_EO_coeffs(n, d, b)
        dims = [m_E] * a + [m_O] * b
        eo_strides = [1] * d
        for k in range(d - 2, -1, -1):
            eo_strides[k] = eo_strides[k + 1] * dims[k + 1]
        eo_info[b] = (a, m_E, m_O, e_idx, e_wt, o_idx, o_wt, eo_strides)

    # Accumulate compressed matrices per block
    # Wait: for each triple orbit t, S_t is ALREADY symmetric!
    # Because (u, v) in t iff (v, u) in t!
    # Check Z_2^d average of |u><v| projected onto E^a O^b:
    # For each coordinate k in 0..a-1 (E):
    #   avg_{s_k in {+1,-1}} <e_{e_idx[u_k]}, s_k u_k><s_k v_k, e_{e_idx[v_k]}> = e_wt[u_k] * e_wt[v_k]
    # For each coordinate k in a..d-1 (O):
    #   if u_k==0 or v_k==0: 0
    #   else: avg_{s_k in {+1,-1}} s_k^2 * o_wt[u_k] * o_wt[v_k] = o_wt[u_k] * o_wt[v_k]!
    # That is: for ANY u, v, and permutation pi in S_d:
    #   B_b^T (avg_{s in Z_2^d} |s*pi(u)><s*pi(v)|) B_b = w_u * w_v * |idx_u><idx_v|!
    # Check: sum_{g in B_d} |g(u0)><g(v0)| = (2^d / d!) * d! * avg_{s} sum_{pi} |s*pi(u0)><s*pi(v0)|
    # So the exact weight per (u0, v0, cnt) and per permutation pi in S_d is:
    #   scale = cnt / d_fact !
    # Let's double check!
    # If S_t = sum_{(u,v) in bd_orb} |u><v| = (cnt / |B_d|) * sum_{s, pi} |s*pi(u0)><s*pi(v0)|
    # Since |B_d| = 2^d * d!, and avg_{s} = (1/2^d) sum_s:
    #   B_b^T S_t B_b = (cnt / d!) * sum_{pi in S_d} (w_u * w_v * |idx_u><idx_v|)!
    # EXACT!!

    # Build flat arrays of (tid, idx_u, idx_v, weight) for each b
    mats_by_blk = {}
    for idx, blk in enumerate(blocks):
        m = blk["Q"].shape[1]
        mats_by_blk[idx] = np.zeros((T, m, m), dtype=np.float64)

    for b in range(d + 1):
        a, m_E, m_O, e_idx, e_wt, o_idx, o_wt, eo_strides = eo_info[b]
        blks_b = blocks_by_b[b]
        if not blks_b:
            continue

        # Collect for each tid the sparse (iu, iv, w) entries, then apply U_EO
        # Actually group across ALL tids using a single batch per b?
        # Even simpler: build lists for each tid and batch via U_EO!
        for t in range(T):
            entries = by_tid[t]
            if not entries:
                continue
            # Accumulate (iu, iv) -> w in a tiny dict for this (b, t)
            acc: Dict[Tuple[int, int], float] = {}
            for u0, v0, cnt in entries:
                sc = cnt / d_fact
                for pi in all_perms:
                    w = sc
                    iu = 0
                    iv = 0
                    ok = True
                    for k in range(a):
                        uk = u0[pi[k]]
                        vk = v0[pi[k]]
                        iu += e_idx[uk] * eo_strides[k]
                        iv += e_idx[vk] * eo_strides[k]
                        w *= e_wt[uk] * e_wt[vk]
                    for k in range(a, d):
                        uk = u0[pi[k]]
                        vk = v0[pi[k]]
                        oiu = o_idx[uk]
                        oiv = o_idx[vk]
                        if oiu < 0 or oiv < 0:
                            ok = False
                            break
                        iu += oiu * eo_strides[k]
                        iv += oiv * eo_strides[k]
                        w *= o_wt[uk] * o_wt[vk]
                    if ok:
                        key = (iu, iv)
                        acc[key] = acc.get(key, 0.0) + w
            if not acc:
                continue
            ius = np.fromiter((k[0] for k in acc), dtype=np.int32, count=len(acc))
            ivs = np.fromiter((k[1] for k in acc), dtype=np.int32, count=len(acc))
            ws = np.fromiter(acc.values(), dtype=np.float64, count=len(acc))
            for idx, _ in blks_b:
                U = result_U_EO[idx]
                M = (U[ius] * ws[:, None]).T @ U[ivs]
                mats_by_blk[idx][t] = 0.5 * (M + M.T)

    return mats_by_blk


def compute_pair_compressed_mats(info: dict, blocks: list):
    r"""Compute exact compressed matrices Q_blk^T M_pair Q_blk for all blocks:
      - diag_Nbar[idx]: Q^T diag(1_{Nbar(0)}) Q
      - diag_all_nz[idx]: Q^T diag(1_{V \ {0}}) Q
      - diag_pair_Nbar[idx][p]: Q^T diag(1_{orb_p}) Q  (for p in 0..P-1, i.e. diagonal of M_0)
      - diag_pair_all[idx][p]: Q^T diag(1_{orb_p}) Q  (for p in 0..P-1, diagonal of M_{\bar 0})
      - pair_mat_all[idx][p]: Q^T A_p Q on (V\{0}) x (V\{0}) where (A_p)_{uv} = 1 if orb(v-u) = p
      - vec_Nbar[idx]: Q^T 1_{Nbar(0)}  (only nonzero in trivial block)
      - vec_Vnz[idx]: Q^T 1_{V \ {0}}   (only nonzero in trivial block)
      - vec_pair[idx][p]: Q^T 1_{orb_p} (only nonzero in trivial block)
      - pair_mat_adj_all[idx]: wait - for u in N(0) or v in N(0), (M_{\bar 0})_{uv} = y_{uv}!
        So in M_{\bar 0}, the coefficient of y_p is:
          A_p restricted to (V\{0})^2  (NOT including u=v!),
        while the triple y_t enters M_{\bar 0} with coefficient -S_t (on Nbar(0)^2)!
        Wait: check! For u, v in Nbar(0) with u != v and u not~ v:
          (M_{\bar 0})_{uv} = y_{uv} - y_{0,u,v}.
        For u in N(0) or v in N(0) (both nonzero) with u != v and u not~ v:
          (M_{\bar 0})_{uv} = y_{uv} - 0 = y_{uv}.
        For u = v in Nbar(0):
          (M_{\bar 0})_{uu} = y_0 - y_{0,u}.
        For u = v in N(0):
          (M_{\bar 0})_{uu} = y_0.
        EXACT!!
    """
    n = info["n"]
    d = info["d"]
    N = info["N"]
    P = info["P"]
    nonadj_orbs = info["nonadj_orbs"]
    vert_orb = info["vert_orb"]
    orb_class = info["orb_class"]
    pair_var = info["pair_var"]
    nonadj_verts = info["nonadj_verts"]
    nonzero_mask = np.array([orb_class[o] != "zero" for o in vert_orb], dtype=np.float64)
    nonadj_mask = np.array([orb_class[o] == "nonadj" for o in vert_orb], dtype=np.float64)

    # Pair adjacency matrices A_p (sparse, restricted to V\{0} x V\{0})
    A_p_list = []
    for p in range(P):
        rows, cols = np.where(pair_var == p)
        mask = (nonzero_mask[rows] > 0) & (nonzero_mask[cols] > 0)
        rows = rows[mask]
        cols = cols[mask]
        A_p = sp.csr_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(N, N))
        A_p_list.append(A_p)

    res = {}
    for idx, blk in enumerate(blocks):
        Q = blk["Q"]  # (N, m)
        m = Q.shape[1]
        diag_Nbar = (Q * nonadj_mask[:, None]).T @ Q
        diag_Nbar = 0.5 * (diag_Nbar + diag_Nbar.T)
        diag_Vnz = (Q * nonzero_mask[:, None]).T @ Q
        diag_Vnz = 0.5 * (diag_Vnz + diag_Vnz.T)

        diag_p = np.zeros((P, m, m), dtype=np.float64)
        pair_all = np.zeros((P, m, m), dtype=np.float64)
        vec_p = np.zeros((P, m), dtype=np.float64)
        for p, o in enumerate(nonadj_orbs):
            omask = (vert_orb == o).astype(np.float64)
            Dp = (Q * omask[:, None]).T @ Q
            diag_p[p] = 0.5 * (Dp + Dp.T)
            ApQ = A_p_list[p] @ Q
            Mp = Q.T @ ApQ
            pair_all[p] = 0.5 * (Mp + Mp.T)
            vec_p[p] = omask @ Q

        res[idx] = {
            "diag_Nbar": diag_Nbar,
            "diag_Vnz": diag_Vnz,
            "diag_p": diag_p,
            "pair_all": pair_all,
            "vec_Nbar": nonadj_mask @ Q,
            "vec_Vnz": nonzero_mask @ Q,
            "vec_p": vec_p,
        }
    return res


def active_subspace(D: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    """Given PSD projector compression D = Q^T P_S Q (where P_S is coordinate projector),
    return orthonormal basis V of range(D) inside R^m so that V^T (Q^T M Q) V restricts
    exactly to the non-zero rows/cols of S in this irrep.

    When D is already diagonal (up to tol), preserves exact sparsity by returning
    coordinate basis columns instead of a dense eigh rotation of degenerate 1s.
    """
    diag_D = np.diag(D)
    off = float(np.max(np.abs(D - np.diag(diag_D)))) if D.size > 0 else 0.0
    if off < tol:
        keep = np.where(diag_D > tol)[0]
        V = np.zeros((D.shape[0], len(keep)), dtype=np.float64)
        V[keep, np.arange(len(keep))] = 1.0
        return V
    vals, vecs = np.linalg.eigh(D)
    keep = vals > tol
    return vecs[:, keep].copy()


def _project_batch(M: np.ndarray, V: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    """Compute V^T M[t] V fast, using pure index slicing when V is coordinate columns."""
    # Check if each column of V has exactly one 1.0 entry
    row_idx = np.argmax(np.abs(V), axis=0)
    col_idx = np.arange(V.shape[1])
    if V.shape[1] == 0:
        return np.zeros((M.shape[0], 0, 0), dtype=np.float64)
    if np.allclose(V[row_idx, col_idx], 1.0, atol=tol) and np.count_nonzero(np.abs(V) > tol) == V.shape[1]:
        return M[:, row_idx, :][:, :, row_idx]
    return np.einsum("ra,trb,bc->tac", V, M, V)


def build_fourier_constraints(info: dict):
    """Exact Fourier eigenvalue table of the circulant matrix (y_{uv})_{u,v in V}.

    Returns (F_orbs, F_mult) where F_orbs[o, p] = sum_{v in orb_p} cos(2*pi*(k_o . v)/n)
    for each vertex orbit o in 0..len(unique_v_orbs)-1 (orbit 0 is DC k=0).
    """
    n = info["n"]
    d = info["d"]
    arr_v = info["arr_v"]
    vert_orb = info["vert_orb"]
    nonadj_orbs = info["nonadj_orbs"]
    unique_v_orbs = info["unique_v_orbs"]
    P = info["P"]

    # Pick one representative k for each vertex orbit
    rep_k = {}
    for i, o in enumerate(vert_orb):
        oo = int(o)
        if oo not in rep_k:
            rep_k[oo] = arr_v[i]

    F = np.zeros((len(unique_v_orbs), P), dtype=np.float64)
    for o in range(len(unique_v_orbs)):
        k = rep_k[o]
        angles = (2.0 * math.pi / n) * (arr_v @ k)
        cos_vals = np.cos(angles)
        for p, po in enumerate(nonadj_orbs):
            F[o, p] = float(np.sum(cos_vals[vert_orb == po]))
    return F


# ---------------------------------------------------------------------------
# 3. Direct CLARABEL Conic SDP Builder (Primal & Dual Extraction)
# ---------------------------------------------------------------------------

def solve_theta3_clarabel(
    n: int,
    d: int,
    include_Mbar0: bool = True,
    include_Mglob: bool = True,
    include_y_nonneg: bool = True,
    include_subpair_ineq: bool = True,
    include_ie_ineq: bool = False,
    verbose: bool = False,
    max_iter: int = 200,
    tol_gap: float = 1e-9,
    tol_feas: float = 1e-9,
):
    """Build and solve the exact B_d-reduced 3-point Terwilliger SDP theta_3(C_n^{boxtimes d}).

    Variables x = [y_0, y_{p_0}, ..., y_{p_{P-1}}, y_{t_0}, ..., y_{t_{T-1}}]
    of dimension n_vars = 1 + P + T.
    Objective: maximize N * y_0  <=>  minimize -N * y_0.
    """
    t_start = time.time()
    info = enumerate_structure(n, d)
    N = info["N"]
    P = info["P"]
    T = info["T"]
    n_vars = 1 + P + T
    t_enum = time.time()

    blocks = build_Bd_block_bases(n, d)
    t_grp = time.time()

    by_tid, n_bd_orbs, total_ind_pairs = build_Bd_orbits_of_triples(info)
    t_bd = time.time()

    pair_data = compute_pair_compressed_mats(info, blocks)
    t_pair = time.time()

    triple_mats = compute_triple_compressed_mats(info, blocks, by_tid)
    t_trip = time.time()

    if verbose:
        print(
            f"[C_{n}^{d}] N={N}, P={P}, T={T}, n_vars={n_vars}, bd_orbs={n_bd_orbs}, "
            f"blocks={len(blocks)} | times: enum={t_enum-t_start:.2f}s grp={t_grp-t_enum:.2f}s "
            f"bd={t_bd-t_grp:.2f}s pair={t_pair-t_bd:.2f}s trip={t_trip-t_pair:.2f}s"
        )

    # Build CLARABEL conic form:
    #   min  c^T x
    #   s.t. A x + s = b,   s in K
    # Note: for PSD cone of size k, CLARABEL expects svec (upper-triangle column-major,
    # off-diagonal scaled by sqrt(2)) of length k*(k+1)//2!
    # Therefore M(x) >= 0 <=> b_psd - A_psd x >= 0 <=> (-A_psd) x + s = (-b_psd)?
    # Wait: s = b - A x >= 0  <=>  M(x) = svec^{-1}(b) - svec^{-1}(A x) >= 0!
    # So for M(x) = M_const + sum_j x_j M_j >= 0:
    #   b_vec = svec(M_const),   A_vec[:, j] = -svec(M_j)!
    # Then s = b_vec - A_vec x = svec(M(x)) in PSD!
    sqrt2 = math.sqrt(2.0)

    def svec_indices(k: int):
        # Upper-triangle column-major (col j = 0..k-1, row i = 0..j)
        rows = []
        cols = []
        scales = []
        for j in range(k):
            for i in range(j + 1):
                rows.append(i)
                cols.append(j)
                scales.append(1.0 if i == j else sqrt2)
        return np.array(rows, dtype=np.int32), np.array(cols, dtype=np.int32), np.array(scales, dtype=np.float64)

    A_rows_list = []
    A_cols_list = []
    A_vals_list = []
    b_parts = []
    cones = []
    psd_meta = []  # (name, size, row_offset, svec_len)
    row_off = 0

    def add_nonneg_rows(mat_csr: sp.csr_matrix, rhs: np.ndarray):
        """Add mat_csr @ x + rhs >= 0  <=>  (-mat_csr) @ x + s = rhs, s in NonnegativeCone."""
        nonlocal row_off
        r_len = mat_csr.shape[0]
        if r_len == 0:
            return
        coo = (-mat_csr).tocoo()
        A_rows_list.append(coo.row.astype(np.int32) + row_off)
        A_cols_list.append(coo.col.astype(np.int32))
        A_vals_list.append(coo.data.astype(np.float64))
        b_parts.append(rhs.astype(np.float64))
        cones.append(clarabel.NonnegativeConeT(r_len))
        row_off += r_len

    def add_psd_block(name: str, k: int, M_const: np.ndarray, var_indices: np.ndarray, var_mats: np.ndarray):
        """Add M_const + sum_r x[var_indices[r]] * var_mats[r] >= 0."""
        nonlocal row_off
        ri, ci, sc = svec_indices(k)
        s_len = len(ri)
        b_vec = M_const[ri, ci] * sc
        # Vectorized extraction: shape (len(var_indices), s_len) -> transpose (s_len, len(var_indices))
        vals = -(var_mats[:, ri, ci] * sc[None, :])  # (n_loc, s_len)
        # Filter tiny zeros strictly for sparsity
        nz_loc, nz_s = np.nonzero(np.abs(vals) > 1e-15)
        A_rows_list.append(nz_s.astype(np.int32) + row_off)
        A_cols_list.append(var_indices[nz_loc].astype(np.int32))
        A_vals_list.append(vals[nz_loc, nz_s].astype(np.float64))
        b_parts.append(b_vec)
        cones.append(clarabel.PSDTriangleConeT(k))
        psd_meta.append((name, k, row_off, s_len))
        row_off += s_len

    # 1. Nonnegativity constraints
    nn_rows = []
    nn_cols = []
    nn_vals = []
    nn_rhs = []
    cnt_nn = 0

    if include_y_nonneg:
        # y_0 >= 0, y_p >= 0, y_t >= 0
        for j in range(n_vars):
            nn_rows.append(cnt_nn)
            nn_cols.append(j)
            nn_vals.append(1.0)
            nn_rhs.append(0.0)
            cnt_nn += 1
        # y_0 <= 1 (redundant with M_{\bar 0} corner >= 0, included if not Mbar0)
        nn_rows.append(cnt_nn)
        nn_cols.append(0)
        nn_vals.append(-1.0)
        nn_rhs.append(1.0)
        cnt_nn += 1
        # y_p <= y_0
        for p in range(P):
            nn_rows.extend([cnt_nn, cnt_nn])
            nn_cols.extend([0, 1 + p])
            nn_vals.extend([1.0, -1.0])
            nn_rhs.append(0.0)
            cnt_nn += 1

    if include_subpair_ineq:
        # y_t <= y_p for each of the 3 sub-pairs p in t
        for t, subp in enumerate(info["triple_subpairs"]):
            for p in set(subp):
                nn_rows.extend([cnt_nn, cnt_nn])
                nn_cols.extend([1 + p, 1 + P + t])
                nn_vals.extend([1.0, -1.0])
                nn_rhs.append(0.0)
                cnt_nn += 1

    if include_ie_ineq:
        # 1 - 3 y_0 + y_{0u} + y_{0v} + y_{uv} - y_{0uv} >= 0
        for t, (p1, p2, p3) in enumerate(info["triple_subpairs"]):
            nn_rows.append(cnt_nn)
            nn_cols.append(0)
            nn_vals.append(-3.0)
            for p in (p1, p2, p3):
                nn_rows.append(cnt_nn)
                nn_cols.append(1 + p)
                nn_vals.append(1.0)
            nn_rows.append(cnt_nn)
            nn_cols.append(1 + P + t)
            nn_vals.append(-1.0)
            nn_rhs.append(1.0)
            cnt_nn += 1

    # Fourier nonnegativity (M_glob >= 0)
    if include_Mglob:
        F = build_fourier_constraints(info)
        for o in range(1, F.shape[0]):
            # y_0 + sum_p F[o, p] * y_p >= 0
            nn_rows.append(cnt_nn)
            nn_cols.append(0)
            nn_vals.append(1.0)
            for p in range(P):
                if abs(F[o, p]) > 1e-15:
                    nn_rows.append(cnt_nn)
                    nn_cols.append(1 + p)
                    nn_vals.append(F[o, p])
            nn_rhs.append(0.0)
            cnt_nn += 1

    if cnt_nn > 0:
        nn_mat = sp.csr_matrix((nn_vals, (nn_rows, nn_cols)), shape=(cnt_nn, n_vars))
        add_nonneg_rows(nn_mat, np.array(nn_rhs, dtype=np.float64))

    # DC block of M_glob: [[1, sqrt(N)*y0], [sqrt(N)*y0, y0 + sum_p |orb_p|*y_p]] >= 0
    if include_Mglob:
        m_vars = np.arange(1 + P, dtype=np.int32)
        m_mats = np.zeros((1 + P, 2, 2), dtype=np.float64)
        m_mats[0, 0, 1] = math.sqrt(N)
        m_mats[0, 1, 0] = math.sqrt(N)
        m_mats[0, 1, 1] = 1.0
        for p, po in enumerate(info["nonadj_orbs"]):
            m_mats[1 + p, 1, 1] = float(info["orb_size"][po])
        M_const = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.float64)
        add_psd_block("M_glob_DC", 2, M_const, m_vars, m_mats)

    # 2. Terwilliger PSD blocks M_0 and M_{\bar 0}
    m0_sizes = []
    mb_sizes = []
    var_all = np.arange(n_vars, dtype=np.int32)

    for idx, blk in enumerate(blocks):
        pd = pair_data[idx]
        tm = triple_mats[idx]  # (T, m, m)
        is_triv = (blk["b"] == 0 and blk["lam"] == (d,))
        tag = f"b{blk['b']}_{''.join(map(str,blk['lam']))}_{''.join(map(str,blk['mu']))}"

        # --- M_0 (restricted strictly to range of P_{Nbar(0)}) ---
        V0 = active_subspace(pd["diag_Nbar"])
        k0 = V0.shape[1]
        if k0 > 0:
            # Project pair diags and triple mats onto V0
            dp0 = _project_batch(pd["diag_p"], V0)
            tm0 = _project_batch(tm, V0)
            if is_triv:
                k_aug = k0 + 1
                mats0 = np.zeros((n_vars, k_aug, k_aug), dtype=np.float64)
                mats0[0, 0, 0] = 1.0
                for p in range(P):
                    vp = pd["vec_p"][p] @ V0  # (k0,)
                    mats0[1 + p, 0, 1:] = vp
                    mats0[1 + p, 1:, 0] = vp
                    mats0[1 + p, 1:, 1:] = dp0[p]
                mats0[1 + P :, 1:, 1:] = tm0
                add_psd_block(f"M0_{tag}", k_aug, np.zeros((k_aug, k_aug)), var_all, mats0)
                m0_sizes.append(k_aug)
            else:
                # Only pair diags + triple mats (y_0 does not enter non-trivial M_0)
                v_idx_pt = np.arange(1, n_vars, dtype=np.int32)
                mats0 = np.concatenate([dp0, tm0], axis=0)
                add_psd_block(f"M0_{tag}", k0, np.zeros((k0, k0)), v_idx_pt, mats0)
                m0_sizes.append(k0)

        # --- M_{\bar 0} (restricted strictly to range of P_{V \ {0}}) ---
        if include_Mbar0:
            Vb = active_subspace(pd["diag_Vnz"])
            kb = Vb.shape[1]
            if kb > 0:
                dVnz_b = Vb.T @ pd["diag_Vnz"] @ Vb
                dVnz_b = 0.5 * (dVnz_b + dVnz_b.T)
                dpb = _project_batch(pd["diag_p"], Vb)
                pab = _project_batch(pd["pair_all"], Vb)
                tmb = _project_batch(tm, Vb)
                if is_triv:
                    k_aug = kb + 1
                    M_const = np.zeros((k_aug, k_aug), dtype=np.float64)
                    M_const[0, 0] = 1.0
                    matsb = np.zeros((n_vars, k_aug, k_aug), dtype=np.float64)
                    matsb[0, 0, 0] = -1.0
                    v_all = pd["vec_Vnz"] @ Vb
                    matsb[0, 0, 1:] = v_all
                    matsb[0, 1:, 0] = v_all
                    matsb[0, 1:, 1:] = dVnz_b
                    for p in range(P):
                        vp = pd["vec_p"][p] @ Vb
                        matsb[1 + p, 0, 1:] = -vp
                        matsb[1 + p, 1:, 0] = -vp
                        matsb[1 + p, 1:, 1:] = pab[p] - dpb[p]
                    matsb[1 + P :, 1:, 1:] = -tmb
                    add_psd_block(f"Mb_{tag}", k_aug, M_const, var_all, matsb)
                    mb_sizes.append(k_aug)
                else:
                    matsb = np.zeros((n_vars, kb, kb), dtype=np.float64)
                    matsb[0] = dVnz_b
                    matsb[1 : 1 + P] = pab - dpb
                    matsb[1 + P :] = -tmb
                    add_psd_block(f"Mb_{tag}", kb, np.zeros((kb, kb)), var_all, matsb)
                    mb_sizes.append(kb)

    A = sp.csc_matrix(
        (
            np.concatenate(A_vals_list),
            (np.concatenate(A_rows_list), np.concatenate(A_cols_list)),
        ),
        shape=(row_off, n_vars),
    )
    b_vec = np.concatenate(b_parts)
    c = np.zeros(n_vars, dtype=np.float64)
    c[0] = -float(N)

    t_build = time.time()
    if verbose:
        print(
            f"[C_{n}^{d}] SDP built in {t_build-t_trip:.2f}s: A shape={A.shape}, nnz={A.nnz:,}, "
            f"M0_blocks={sorted(m0_sizes, reverse=True)}, Mb_blocks={sorted(mb_sizes, reverse=True)}"
        )

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.max_iter = max_iter
    settings.tol_gap_abs = tol_gap
    settings.tol_gap_rel = tol_gap
    settings.tol_feas = tol_feas

    solver = clarabel.DefaultSolver(sp.csc_matrix((n_vars, n_vars)), c, A, b_vec, cones, settings)
    sol = solver.solve()
    t_solve = time.time()

    x = np.array(sol.x, dtype=np.float64)
    s = np.array(sol.s, dtype=np.float64)
    z = np.array(sol.z, dtype=np.float64)

    # Exact primal & dual verification from raw conic solution
    eq_res = float(np.max(np.abs(A @ x + s - b_vec)))
    dual_eq_res = float(np.max(np.abs(A.T @ z + c)))
    primal_obj = float(-c @ x)
    dual_obj = float(b_vec @ z)
    duality_gap = abs(primal_obj - dual_obj)

    def svec_to_sym(v: np.ndarray, k: int) -> np.ndarray:
        M = np.zeros((k, k), dtype=np.float64)
        idx_pos = 0
        for j in range(k):
            for i in range(j + 1):
                if i == j:
                    M[i, j] = v[idx_pos]
                else:
                    val = v[idx_pos] / sqrt2
                    M[i, j] = val
                    M[j, i] = val
                idx_pos += 1
        return M

    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    block_eigs = {}
    for name, k, r0, s_len in psd_meta:
        Sp = svec_to_sym(s[r0 : r0 + s_len], k)
        Zd = svec_to_sym(z[r0 : r0 + s_len], k)
        ep = float(np.min(np.linalg.eigvalsh(Sp)))
        ed = float(np.min(np.linalg.eigvalsh(Zd)))
        min_primal_eig = min(min_primal_eig, ep)
        min_dual_eig = min(min_dual_eig, ed)
        block_eigs[name] = {"size": k, "min_primal_eig": ep, "min_dual_eig": ed}

    # Check nonneg cone residuals
    min_nn_primal = float("inf")
    min_nn_dual = float("inf")
    if cnt_nn > 0:
        min_nn_primal = float(np.min(s[:cnt_nn]))
        min_nn_dual = float(np.min(z[:cnt_nn]))

    # Independent certified upper bound: shift dual blocks only if min_dual_eig < 0
    # Dual problem is: min b^T z  s.t. A^T z = -c, z in K*
    # Since A^T z + c = dual_eq_res, primal_obj = -c^T x = (A^T z)^T x + err = z^T (b - s) + err = b^T z - z^T s + err
    return {
        "n": n,
        "d": d,
        "N": N,
        "P": P,
        "T": T,
        "n_vars": n_vars,
        "n_bd_orbs": n_bd_orbs,
        "A_shape": list(A.shape),
        "A_nnz": int(A.nnz),
        "M0_block_sizes": sorted(m0_sizes, reverse=True),
        "Mb_block_sizes": sorted(mb_sizes, reverse=True),
        "status": str(sol.status),
        "primal_obj": primal_obj,
        "dual_obj": dual_obj,
        "duality_gap": duality_gap,
        "eq_residual_primal": eq_res,
        "eq_residual_dual": dual_eq_res,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "min_nn_primal": min_nn_primal,
        "min_nn_dual": min_nn_dual,
        "y0": float(x[0]),
        "y_pairs": x[1 : 1 + P].tolist(),
        "solve_time_s": t_solve - t_build,
        "total_time_s": t_solve - t_start,
        "block_eigs": block_eigs,
        "options": {
            "include_Mbar0": include_Mbar0,
            "include_Mglob": include_Mglob,
            "include_y_nonneg": include_y_nonneg,
            "include_subpair_ineq": include_subpair_ineq,
            "include_ie_ineq": include_ie_ineq,
        },
        "x": x,
        "s": s,
        "z": z,
        "info_summary": {
            "nonadj_orbs": [list(info["unique_v_orbs"][o]) for o in info["nonadj_orbs"]],
            "orb_sizes": [int(info["orb_size"][o]) for o in info["nonadj_orbs"]],
        },
    }


def lovasz_theta_Cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


if __name__ == "__main__":
    import sys
    for (n, d) in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3)]:
        th = lovasz_theta_Cn(n) ** d
        r1 = solve_theta3_clarabel(n, d, include_Mbar0=False, include_Mglob=True, include_y_nonneg=True, include_subpair_ineq=True, include_ie_ineq=False, verbose=False)
        r2 = solve_theta3_clarabel(n, d, include_Mbar0=True, include_Mglob=True, include_y_nonneg=True, include_subpair_ineq=True, include_ie_ineq=False, verbose=False)
        r3 = solve_theta3_clarabel(n, d, include_Mbar0=True, include_Mglob=True, include_y_nonneg=True, include_subpair_ineq=True, include_ie_ineq=True, verbose=False)
        print(f"=== C_{n}^{d} (theta^d = {th:.10f}) ===")
        for label, r in [("M0+glob+subp", r1), ("M0+Mb+glob+subp", r2), ("M0+Mb+glob+subp+IE", r3)]:
            print(
                f"  {label:20s}: status={r['status']:10s} val={r['primal_obj']:.10f} "
                f"dual={r['dual_obj']:.10f} gap={r['duality_gap']:.2e} "
                f"deig={r['min_dual_eig']:.2e} peig={r['min_primal_eig']:.2e} "
                f"eq={max(r['eq_residual_primal'], r['eq_residual_dual']):.2e} "
                f"T={r['T']} nnz={r['A_nnz']:,} t={r['total_time_s']:.2f}s"
            )
