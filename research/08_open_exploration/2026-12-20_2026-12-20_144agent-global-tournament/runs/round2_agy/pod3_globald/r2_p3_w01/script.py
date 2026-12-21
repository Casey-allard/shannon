#!/usr/bin/env python3
"""
Exact D_{14}^d rtimes S_d and H_0-stabilized vertex/pair/triple orbit census
on C_7^{boxtimes d} for d=1..4 (primary target: d=4, 2401 vertices, |Nbar(0)|=2320).

Group definitions:
  G   = Aut(C_7^{boxtimes d}) = D_{14} wr S_d = Z_7^d rtimes ({+-1}^d rtimes S_d)
        |G| = 14^d * d!  (d=4: 921,984)
  H_0 = Stab_G(0) = B_d = {+-1}^d rtimes S_d   (hyperoctahedral group)
        |H_0| = 2^d * d! (d=4: 384)

All orbit enumerations are computed exactly with integer arithmetic and
independently verified by:
  1. Burnside's Lemma over H_0, H_0 x S_2, and H_0 x S_3.
  2. Orbit-stabilizer theorem & exact domain partition sums.
  3. Induced 3-vertex subgraph count identity: |I3| + |1edge| + |P3| + |K3| = C(7^d, 3).
  4. Exact Wedderburn decomposition using B_d's irreducible character table
     (verified by exact row & column orthogonality).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

M = 7
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Symmetric group S_n and Hyperoctahedral group B_n = {+-1}^n rtimes S_n
# ---------------------------------------------------------------------------

def partitions(n: int) -> List[Tuple[int, ...]]:
    """All integer partitions of n in descending lexicographic order."""
    if n == 0:
        return [()]
    res: List[Tuple[int, ...]] = []

    def rec(rem: int, max_part: int, cur: List[int]) -> None:
        if rem == 0:
            res.append(tuple(cur))
            return
        for p in range(min(rem, max_part), 0, -1):
            cur.append(p)
            rec(rem - p, p, cur)
            cur.pop()

    rec(n, n, [])
    return res


def hook_content_dim_sn(lam: Tuple[int, ...]) -> int:
    """Dimension of S_n irrep indexed by partition lam via hook-length formula."""
    n = sum(lam)
    if n == 0:
        return 1
    hooks = 1
    for i, row_len in enumerate(lam):
        for j in range(row_len):
            col_len = sum(1 for r in lam if r > j)
            hooks *= (row_len - j) + (col_len - i) - 1
    return math.factorial(n) // hooks


def murnaghan_nakayama(lam: Tuple[int, ...], mu: Tuple[int, ...]) -> int:
    """Exact S_n irreducible character chi^lam(cycle_type=mu)."""
    if not mu:
        return 1 if not lam else 0
    # Represent Young diagram as beta-numbers: lam_i + k - 1 - i
    r = mu[0]
    rest = mu[1:]
    # Pad lam to sufficient length
    k = max(len(lam), r + 1)
    lam_p = lam + (0,) * (k - len(lam))
    betas = [lam_p[i] + k - 1 - i for i in range(k)]
    beta_set = set(betas)
    total = 0
    for idx, b in enumerate(betas):
        nb = b - r
        if nb < 0 or nb in beta_set:
            continue
        # Count elements strictly between nb and b -> leg length
        leg = sum(1 for x in betas if nb < x < b)
        new_betas = sorted((nb if i == idx else betas[i]) for i in range(k))
        # Reverse to descending
        new_betas.reverse()
        new_lam_list = [new_betas[i] - (k - 1 - i) for i in range(k)]
        # Strip trailing zeros
        while new_lam_list and new_lam_list[-1] == 0:
            new_lam_list.pop()
        sign = -1 if (leg % 2 == 1) else 1
        total += sign * murnaghan_nakayama(tuple(new_lam_list), rest)
    return total


def signed_perm_cycle_type(signs: Tuple[int, ...], perm: Tuple[int, ...]) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
    """
    Signed cycle type (pos_cycles, neg_cycles) of g in B_d acting by
    (g(v))_i = signs[i] * v[perm[i]].
    A cycle is positive iff the product of signs along the cycle is +1.
    Returns both tuples sorted descending.
    """
    d = len(perm)
    visited = [False] * d
    pos: List[int] = []
    neg: List[int] = []
    for start in range(d):
        if visited[start]:
            continue
        cur = start
        length = 0
        sgn_prod = 1
        while not visited[cur]:
            visited[cur] = True
            sgn_prod *= signs[cur]
            cur = perm[cur]
            length += 1
        if sgn_prod == 1:
            pos.append(length)
        else:
            neg.append(length)
    pos.sort(reverse=True)
    neg.sort(reverse=True)
    return (tuple(pos), tuple(neg))


def build_Bd_group_and_characters(d: int):
    """
    Build H_0 = B_d = {+-1}^d rtimes S_d and its exact irreducible character table.
    Convention: (g * v)_i = signs[i] * v[perm[i]].
    Composition: (g1 * g2)(v)_i = signs1[i] * signs2[perm1[i]] * v[perm2[perm1[i]]].
    """
    elements: List[Tuple[Tuple[int, ...], Tuple[int, ...]]] = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            elements.append((signs, perm))
    order = len(elements)
    assert order == (2 ** d) * math.factorial(d)

    # Conjugacy classes via signed cycle type
    elem_ctype = [signed_perm_cycle_type(s, p) for s, p in elements]
    class_keys = sorted(set(elem_ctype), key=lambda ct: (sum(ct[1]), ct[0], ct[1]))
    class_to_idx = {ct: i for i, ct in enumerate(class_keys)}
    elem_class = [class_to_idx[ct] for ct in elem_ctype]
    class_sizes = [elem_class.count(i) for i in range(len(class_keys))]

    # Irreps indexed by bipartitions (lam, mu) with |lam| + |mu| = d
    irreps: List[Tuple[Tuple[int, ...], Tuple[int, ...]]] = []
    for a in range(d, -1, -1):
        b = d - a
        for lam in partitions(a):
            for mu in partitions(b):
                irreps.append((lam, mu))
    assert len(irreps) == len(class_keys), f"Irrep count {len(irreps)} != class count {len(class_keys)}"

    # Exact B_d character formula (Geck-Pfeiffer / Young-Specht / Macdonald Ch. I App. B):
    # For bipartition (lam, mu) with |lam|=a, |mu|=b, and signed cycle type (alpha, beta):
    # Partition the multiset of cycles alpha into alpha1 U alpha2 (with |alpha1|+|beta1|=a)
    # and beta into beta1 U beta2 (with |alpha2|+|beta2|=b); sum over all subsets of cycles:
    #   (-1)^{|beta2_parts|} * chi^lam(alpha1 U beta1) * chi^mu(alpha2 U beta2)
    # where |beta2_parts| is the NUMBER of negative cycles assigned to mu!
    # Wait: let's verify exact formula via row & column orthogonality!
    def chi_bd(lam: Tuple[int, ...], mu: Tuple[int, ...],
               alpha: Tuple[int, ...], beta: Tuple[int, ...]) -> int:
        a = sum(lam)
        # All subsets of alpha and beta (by index)
        cycles = [(c, 1) for c in alpha] + [(c, -1) for c in beta]
        total = 0
        # Enumerate subsets via bitmask (for d<=4, at most 4 cycles -> 16 masks!)
        m = len(cycles)
        for mask in range(1 << m):
            s1 = 0
            c1: List[int] = []
            c2: List[int] = []
            neg_in_2 = 0
            for i in range(m):
                length, sgn = cycles[i]
                if (mask >> i) & 1:
                    s1 += length
                    c1.append(length)
                else:
                    c2.append(length)
                    if sgn == -1:
                        neg_in_2 += 1
            if s1 != a:
                continue
            c1.sort(reverse=True)
            c2.sort(reverse=True)
            val = murnaghan_nakayama(lam, tuple(c1)) * murnaghan_nakayama(mu, tuple(c2))
            if neg_in_2 % 2 == 1:
                val = -val
            total += val
        return total

    char_table = np.zeros((len(irreps), len(class_keys)), dtype=np.int64)
    irrep_dims: List[int] = []
    for i, (lam, mu) in enumerate(irreps):
        a, b = sum(lam), sum(mu)
        dim = math.comb(d, a) * hook_content_dim_sn(lam) * hook_content_dim_sn(mu)
        irrep_dims.append(dim)
        for j, (alpha, beta) in enumerate(class_keys):
            char_table[i, j] = chi_bd(lam, mu, alpha, beta)
        assert char_table[i, class_to_idx[((1,) * d, ())]] == dim

    # Exact orthogonality verification (rows & columns)
    cs_arr = np.array(class_sizes, dtype=np.int64)
    for i in range(len(irreps)):
        for j in range(len(irreps)):
            s = int(np.sum(cs_arr * char_table[i] * char_table[j]))
            expected = order if i == j else 0
            assert s == expected, f"Row orthogonality failed at ({i},{j}): {s} != {expected}"
    for j in range(len(class_keys)):
        for k in range(len(class_keys)):
            s = int(np.sum(char_table[:, j] * char_table[:, k]))
            expected = (order // class_sizes[j]) if j == k else 0
            assert s == expected, f"Col orthogonality failed at ({j},{k}): {s} != {expected}"
    assert sum(dim * dim for dim in irrep_dims) == order

    return {
        "d": d,
        "order": order,
        "elements": elements,
        "class_keys": class_keys,
        "class_sizes": class_sizes,
        "elem_class": elem_class,
        "irreps": irreps,
        "irrep_dims": irrep_dims,
        "char_table": char_table,
    }


def apply_group_to_coords(elements: Sequence[Tuple[Tuple[int, ...], Tuple[int, ...]]],
                          coords: np.ndarray) -> np.ndarray:
    """
    Returns int32 array perm_table of shape (|H_0|, N) where perm_table[g_idx, v] = g(v).
    Vertex encoding is base-7 big-endian: v = sum_i coords[v, i] * 7^(d-1-i).
    """
    N, d = coords.shape
    pows = np.array([M ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    # Build lookup
    perm_table = np.empty((len(elements), N), dtype=np.int32)
    for gi, (signs, perm) in enumerate(elements):
        out = np.zeros(N, dtype=np.int32)
        for i in range(d):
            col = coords[:, perm[i]]
            if signs[i] == -1:
                col = (-col) % M
            out += col * pows[i]
        perm_table[gi] = out
    return perm_table


def lee_profile(coord: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical H_0-orbit key on Z_7^d: sorted ascending Lee distances in {0,1,2,3}."""
    return tuple(sorted(min(c, M - c) for c in coord))


# ---------------------------------------------------------------------------
# 2. Core orbit & Burnside engine for C_7^{boxtimes d}
# ---------------------------------------------------------------------------

def encode_vec(c: Sequence[int], pows: Sequence[int]) -> int:
    return sum(ci * pi for ci, pi in zip(c, pows))


def analyze_dimension(d: int, emit_full_tables: bool = False) -> Dict:
    t0 = time.perf_counter()
    grp = build_Bd_group_and_characters(d)
    H_order = grp["order"]
    elements = grp["elements"]
    pows = [M ** (d - 1 - i) for i in range(d)]
    pows_arr = np.array(pows, dtype=np.int32)

    N = M ** d
    coords_list = list(itertools.product(range(M), repeat=d))
    coords = np.array(coords_list, dtype=np.int32)
    # Verify encoding matches index
    assert int(coords[N - 1] @ pows_arr) == N - 1

    # Subtraction table mod 7 in vectorized form via digit tables
    # For fast adj check: is_N0[v] = True iff v != 0 and all coords in {0, 1, 6}
    max_lee = np.max(np.minimum(coords, M - coords), axis=1)
    is_origin = (max_lee == 0)
    is_N0 = (max_lee == 1)
    is_Nbar0 = (max_lee >= 2)
    n_N0 = int(np.sum(is_N0))
    n_Nbar0 = int(np.sum(is_Nbar0))
    assert n_N0 == (3 ** d) - 1
    assert n_Nbar0 == N - (3 ** d)
    assert int(np.sum(is_origin)) == 1

    N0_verts = np.flatnonzero(is_N0).astype(np.int32)
    Nbar0_verts = np.flatnonzero(is_Nbar0).astype(np.int32)

    # Full permutation table: (|H_0|, N)
    perm_table = apply_group_to_coords(elements, coords)

    # Find identity and -I indices in elements
    id_idx = next(i for i, (s, p) in enumerate(elements) if p == tuple(range(d)) and all(x == 1 for x in s))
    neg_idx = next(i for i, (s, p) in enumerate(elements) if p == tuple(range(d)) and all(x == -1 for x in s))
    assert np.array_equal(perm_table[id_idx], np.arange(N, dtype=np.int32))

    # Build group inverse map and multiplication helper (only needed for sanity checks)
    elem_to_idx = {e: i for i, e in enumerate(elements)}

    # --- Helper for subtracting mod 7 encoded vertices ---
    # Precompute 1D digit tables for fast vectorized diff
    # For scalar use:
    def sub_coord(u: int, v: int) -> int:
        res = 0
        for i in range(d):
            a = coords_list[u][i] - coords_list[v][i]
            if a < 0:
                a += M
            res += a * pows[i]
        return res

    # Fast vectorized difference: diff_vec(u, vs) -> array of u - vs mod 7
    def sub_from_array(u: int, vs: np.ndarray) -> np.ndarray:
        dc = (coords[u] - coords[vs]) % M
        return dc @ pows_arr

    # --- Vertex H_0-orbits (= G pair orbits with 0 fixed) ---
    orb_by_profile: Dict[Tuple[int, ...], List[int]] = defaultdict(list)
    for v in range(N):
        orb_by_profile[lee_profile(coords_list[v])].append(v)

    # Sort profiles: origin first, then N(0), then Nbar(0), lexicographically within each
    def prof_sort_key(pr: Tuple[int, ...]):
        mx = max(pr)
        region = 0 if mx == 0 else (1 if mx == 1 else 2)
        return (region, pr)

    profiles_sorted = sorted(orb_by_profile.keys(), key=prof_sort_key)
    vert_orb_id = np.empty(N, dtype=np.int32)
    vertex_orbits = []
    # Map each vertex v to an element g in H_0 sending v -> rep
    to_rep_elem = np.empty(N, dtype=np.int32)
    orb_reps: List[int] = []
    orb_stabs: List[List[int]] = []

    for oid, pr in enumerate(profiles_sorted):
        members = sorted(orb_by_profile[pr])
        rep = members[0]
        # Verify orbit exactness against H_0 action
        actual_orb = sorted(set(int(perm_table[gi, rep]) for gi in range(H_order)))
        assert actual_orb == members, f"Orbit mismatch for {pr}"
        stab = [gi for gi in range(H_order) if perm_table[gi, rep] == rep]
        assert len(stab) * len(members) == H_order
        # Find one element mapping each member -> rep
        for m in members:
            vert_orb_id[m] = oid
        for gi in range(H_order):
            img = int(perm_table[gi, rep])
            # Record inverse: img -> rep
            s, p = elements[gi]
            # Inverse of (s, p): new_p[p[i]] = i, new_s[p[i]] = s[i]
            inv_p = [0] * d
            inv_s = [0] * d
            for i in range(d):
                inv_p[p[i]] = i
                inv_s[p[i]] = s[i]
            to_rep_elem[img] = elem_to_idx[(tuple(inv_s), tuple(inv_p))]
        mx = max(pr)
        region = "origin" if mx == 0 else ("N0" if mx == 1 else "Nbar0")
        # G-orbit size for unordered pair {0, v} (all pairs with x != y)
        g_ordered_size = N * len(members)
        g_unordered_size = (N * len(members)) // 2 if oid != 0 else N
        # Self-inverse check: is -rep in H_0*rep? Always YES because -I in H_0.
        vertex_orbits.append({
            "orbit_id": oid,
            "region": region,
            "lee_profile": list(pr),
            "rep": rep,
            "rep_coord": list(coords_list[rep]),
            "size_H0": len(members),
            "stab_order_H0": len(stab),
            "g_ordered_pair_size": g_ordered_size,
            "g_unordered_pair_size": g_unordered_size,
            "n_nonzero_coords": sum(1 for x in pr if x != 0),
            "n_lee1": sum(1 for x in pr if x == 1),
            "n_lee2": sum(1 for x in pr if x == 2),
            "n_lee3": sum(1 for x in pr if x == 3),
        })
        orb_reps.append(rep)
        orb_stabs.append(stab)

    # Check total vertex orbits match C(d+3, 4)
    assert len(vertex_orbits) == math.comb(d + 3, d)
    n0_oids = [o["orbit_id"] for o in vertex_orbits if o["region"] == "N0"]
    nbar0_oids = [o["orbit_id"] for o in vertex_orbits if o["region"] == "Nbar0"]
    assert len(n0_oids) == math.comb(d + 1, d) - 1
    assert len(nbar0_oids) == len(vertex_orbits) - 1 - len(n0_oids)

    # --- Verify pair counts under G ---
    assert sum(o["g_ordered_pair_size"] for o in vertex_orbits) == N * N
    assert sum(o["g_unordered_pair_size"] for o in vertex_orbits if o["orbit_id"] != 0) == N * (N - 1) // 2

    # --- Canonicalizer for ordered pair (u, v) under H_0 ---
    def canon_pair_H0(u: int, v: int) -> Tuple[int, int]:
        oid = int(vert_orb_id[u])
        rep = orb_reps[oid]
        g_inv = int(to_rep_elem[u])
        v0 = int(perm_table[g_inv, v])
        best_v = min(int(perm_table[s, v0]) for s in orb_stabs[oid])
        return (rep, best_v)

    def canon_pair_H0_unordered(u: int, v: int) -> Tuple[int, int]:
        c1 = canon_pair_H0(u, v)
        c2 = canon_pair_H0(v, u)
        return c1 if c1 <= c2 else c2

    # --- Full G-canonicalizer for ordered triple (0, u, v) via S_3 translations ---
    def canon_triple_G_unordered(u: int, v: int) -> Tuple[int, int]:
        # 6 ordered permutations of (0, u, v), translated so first is 0:
        #   0 first: (u, v), (v, u)
        #   u first: (-u, v-u), (v-u, -u)
        #   v first: (-v, u-v), (u-v, -v)
        nu = int(perm_table[neg_idx, u])
        nv = int(perm_table[neg_idx, v])
        vu = sub_coord(v, u)
        uv = sub_coord(u, v)
        best = canon_pair_H0(u, v)
        for a, b in ((v, u), (nu, vu), (vu, nu), (nv, uv), (uv, nv)):
            c = canon_pair_H0(a, b)
            if c < best:
                best = c
        return best

    # --- Enumerate H_0-orbits on a product region A x B cleanly & exactly ---
    def enumerate_product_orbits(a_oids: List[int], b_mask: np.ndarray,
                                 b_verts: np.ndarray, label: str) -> List[Dict]:
        rows: List[Dict] = []
        total_pairs = 0
        for oid in a_oids:
            rep = orb_reps[oid]
            rep_size = vertex_orbits[oid]["size_H0"]
            stab = orb_stabs[oid]
            # Vectorized stabilizer action on b_verts
            stab_imgs = perm_table[stab][:, b_verts]  # shape (|stab|, |b_verts|)
            min_img = stab_imgs.min(axis=0)
            unique_v, counts = np.unique(min_img, return_counts=True)
            # Precompute diff = u - v mod 7 for unique_v
            diffs = sub_from_array(rep, unique_v)
            for v_int, cnt_int, diff_int in zip(unique_v.tolist(), counts.tolist(), diffs.tolist()):
                if rep == v_int:
                    adj = "diag"
                elif is_N0[diff_int]:
                    adj = "edge"
                else:
                    adj = "nonedge"
                orb_size = rep_size * cnt_int
                stab_ord = H_order // orb_size
                assert stab_ord * orb_size == H_order
                total_pairs += orb_size
                rows.append({
                    "region": label,
                    "u": rep,
                    "v": v_int,
                    "u_oid": oid,
                    "v_oid": int(vert_orb_id[v_int]),
                    "diff_oid": int(vert_orb_id[diff_int]),
                    "adj_type": adj,
                    "size_H0": orb_size,
                    "stab_order_H0": stab_ord,
                })
        expected = sum(vertex_orbits[o]["size_H0"] for o in a_oids) * len(b_verts)
        assert total_pairs == expected, f"{label}: {total_pairs} != {expected}"
        return rows

    nbar_orbs_raw = enumerate_product_orbits(nbar0_oids, is_Nbar0, Nbar0_verts, "Nbar0xNbar0")
    n0_orbs_raw = enumerate_product_orbits(n0_oids, is_N0, N0_verts, "N0xN0")
    cross_orbs_raw = enumerate_product_orbits(n0_oids, is_Nbar0, Nbar0_verts, "N0xNbar0")

    # Classify transpose pairs and G-orbits inside Nbar0 x Nbar0
    key_to_h0id = {(r["u"], r["v"]): i for i, r in enumerate(nbar_orbs_raw)}
    assert len(key_to_h0id) == len(nbar_orbs_raw)

    h0_nbar_ordered: List[Dict] = []
    unord_map: Dict[Tuple[int, int], int] = {}
    g_i3_map: Dict[Tuple[int, int], int] = {}
    g_i3_sizes: Counter = Counter()
    g_i3_h0_counts: Counter = Counter()
    g_1e_map: Dict[Tuple[int, int], int] = {}
    g_1e_sizes: Counter = Counter()

    for i, r in enumerate(nbar_orbs_raw):
        u, v = r["u"], r["v"]
        tr_key = canon_pair_H0(v, u)
        tr_id = key_to_h0id[tr_key]
        self_tr = (tr_id == i)
        unord_key = (u, v) if (u, v) <= tr_key else tr_key
        if unord_key not in unord_map:
            unord_map[unord_key] = len(unord_map)
        unord_id = unord_map[unord_key]

        rec = dict(r)
        rec["h0_pair_id"] = i
        rec["transpose_h0_id"] = tr_id
        rec["self_transpose"] = self_tr
        rec["h0_unord_pair_id"] = unord_id
        if r["adj_type"] == "nonedge":
            g_key = canon_triple_G_unordered(u, v)
            if g_key not in g_i3_map:
                g_i3_map[g_key] = len(g_i3_map)
            gid = g_i3_map[g_key]
            rec["g_triple_id"] = gid
            rec["g_triple_type"] = "I3"
            g_i3_sizes[gid] += N * r["size_H0"]
            g_i3_h0_counts[gid] += 1
        elif r["adj_type"] == "edge":
            # Unique isolated vertex is 0, so G-orbit = unordered H_0 pair orbit!
            if unord_key not in g_1e_map:
                g_1e_map[unord_key] = len(g_1e_map)
            gid = g_1e_map[unord_key]
            rec["g_triple_id"] = gid
            rec["g_triple_type"] = "1edge"
            g_1e_sizes[gid] += N * r["size_H0"]
        else:
            rec["g_triple_id"] = None
            rec["g_triple_type"] = "diag"
        h0_nbar_ordered.append(rec)

    # Verify I3 G-orbit sizes divide by 6 (since unordered triples counted 6x)
    # and compute exact G-orbit records
    g_i3_orbits = []
    # Invert g_i3_map
    g_i3_rep = {gid: gk for gk, gid in g_i3_map.items()}
    total_I3_unord = 0
    for gid in sorted(g_i3_rep.keys()):
        u, v = g_i3_rep[gid]
        assert g_i3_sizes[gid] % 6 == 0
        unord_sz = g_i3_sizes[gid] // 6
        total_I3_unord += unord_sz
        g_sz = N * H_order
        assert (6 * g_sz) % g_i3_sizes[gid] == 0
        stab_G = g_sz // unord_sz
        assert stab_G * unord_sz == g_sz
        dist_prof = tuple(sorted((int(vert_orb_id[u]), int(vert_orb_id[v]), int(vert_orb_id[sub_coord(u, v)]))))
        g_i3_orbits.append({
            "g_i3_id": gid,
            "rep_0uv": [0, u, v],
            "rep_u_coord": list(coords_list[u]),
            "rep_v_coord": list(coords_list[v]),
            "dist_orbit_triple": list(dist_prof),
            "g_unordered_size": unord_sz,
            "stab_order_G": stab_G,
            "n_h0_ordered_orbits": g_i3_h0_counts[gid],
        })

    # Verify 1edge G-orbit sizes divide by 2
    g_1e_rep = {gid: gk for gk, gid in g_1e_map.items()}
    total_1e_unord = 0
    g_1e_stab_hist: Counter = Counter()
    for gid in sorted(g_1e_rep.keys()):
        assert g_1e_sizes[gid] % 2 == 0
        unord_sz = g_1e_sizes[gid] // 2
        total_1e_unord += unord_sz
        g_sz = N * H_order
        assert g_sz % unord_sz == 0
        stab_G = g_sz // unord_sz
        g_1e_stab_hist[stab_G] += 1

    # Classify P3 and K3 from N0 x N0
    g_p3_map: Dict[Tuple[int, int], int] = {}
    g_p3_sizes: Counter = Counter()
    g_k3_map: Dict[Tuple[int, int], int] = {}
    g_k3_sizes: Counter = Counter()
    n0_unord_diag_map: Dict[Tuple[int, int], int] = {}
    n0_unord_edge_map: Dict[Tuple[int, int], int] = {}
    for r in n0_orbs_raw:
        u, v = r["u"], r["v"]
        tr_key = canon_pair_H0(v, u)
        unord_key = (u, v) if (u, v) <= tr_key else tr_key
        if r["adj_type"] == "diag":
            if unord_key not in n0_unord_diag_map:
                n0_unord_diag_map[unord_key] = len(n0_unord_diag_map)
        elif r["adj_type"] == "nonedge":
            if unord_key not in g_p3_map:
                g_p3_map[unord_key] = len(g_p3_map)
            g_p3_sizes[g_p3_map[unord_key]] += N * r["size_H0"]
        elif r["adj_type"] == "edge":
            if unord_key not in n0_unord_edge_map:
                n0_unord_edge_map[unord_key] = len(n0_unord_edge_map)
            gk = canon_triple_G_unordered(u, v)
            if gk not in g_k3_map:
                g_k3_map[gk] = len(g_k3_map)
            g_k3_sizes[g_k3_map[gk]] += N * r["size_H0"]

    total_P3_unord = sum(s // 2 for s in g_p3_sizes.values())
    assert all(s % 2 == 0 for s in g_p3_sizes.values())
    total_K3_unord = sum(s // 6 for s in g_k3_sizes.values())
    assert all(s % 6 == 0 for s in g_k3_sizes.values())

    # Exact global 3-subset partition check: |I3| + |1edge| + |P3| + |K3| == C(N, 3)
    C_N_3 = math.comb(N, 3)
    assert total_I3_unord + total_1e_unord + total_P3_unord + total_K3_unord == C_N_3, (
        f"Triple sum mismatch: {total_I3_unord + total_1e_unord + total_P3_unord + total_K3_unord} != {C_N_3}"
    )

    # --- Counts of H_0-orbits on Nbar(0)^2 by adj_type (ordered & unordered) ---
    ord_counts = Counter(r["adj_type"] for r in h0_nbar_ordered)
    ord_pair_totals = Counter()
    for r in h0_nbar_ordered:
        ord_pair_totals[r["adj_type"]] += r["size_H0"]
    assert ord_pair_totals["diag"] == n_Nbar0
    assert ord_pair_totals["diag"] + ord_pair_totals["edge"] + ord_pair_totals["nonedge"] == n_Nbar0 * n_Nbar0

    unord_seen = {}
    self_tr_counts = Counter()
    for r in h0_nbar_ordered:
        if r["self_transpose"]:
            self_tr_counts[r["adj_type"]] += 1
        uid = r["h0_unord_pair_id"]
        if uid not in unord_seen:
            unord_seen[uid] = r["adj_type"]
    unord_counts = Counter(unord_seen.values())
    for t in ("diag", "edge", "nonedge"):
        assert 2 * unord_counts[t] == ord_counts[t] + self_tr_counts[t]

    # N0xN0 & N0xNbar0 summaries
    n0_ord_counts = Counter(r["adj_type"] for r in n0_orbs_raw)
    n0_pair_totals = Counter()
    for r in n0_orbs_raw:
        n0_pair_totals[r["adj_type"]] += r["size_H0"]
    cross_ord_counts = Counter(r["adj_type"] for r in cross_orbs_raw)
    cross_pair_totals = Counter()
    for r in cross_orbs_raw:
        cross_pair_totals[r["adj_type"]] += r["size_H0"]

    # Check exact re-centering H_0-bijections across triple regions
    assert ord_counts["edge"] == cross_ord_counts["nonedge"]
    assert ord_pair_totals["edge"] == cross_pair_totals["nonedge"]
    assert n0_ord_counts["nonedge"] == cross_ord_counts["edge"]
    assert n0_pair_totals["nonedge"] == cross_pair_totals["edge"]
    assert len(n0_unord_diag_map) == len(n0_oids)

    # Check total ordered pairs in (V\{0})^2
    assert (
        sum(n0_pair_totals.values())
        + 2 * sum(cross_pair_totals.values())
        + sum(ord_pair_totals.values())
        == (N - 1) ** 2
    )

    # --- INDEPENDENT BURNSIDE'S LEMMA VERIFICATION ---
    # Vectorized adjacency check: u ~ v iff max_i dist_C7(u_i, v_i) == 1
    def adj_bool_matrix(u_idx: np.ndarray, v_idx: np.ndarray) -> np.ndarray:
        """Exact boolean matrix (len(u_idx), len(v_idx)) of adjacency in C_7^{boxtimes d}."""
        cu = coords[u_idx]  # (m, d)
        cv = coords[v_idx]  # (n, d)
        # Compute coord-wise diff <= 1 mod 7
        ok = np.ones((len(u_idx), len(v_idx)), dtype=bool)
        for j in range(d):
            dj = (cu[:, j:j+1] - cv[None, :, j]) % M
            ok &= (dj <= 1) | (dj == M - 1)
        # Remove diagonal u == v
        same = (u_idx[:, None] == v_idx[None, :])
        ok &= ~same
        return ok

    # Precompute Nbar0 adjacency matrix (2320x2320 = 5.38 MB bool! super compact)
    # and N0 adjacency matrix (80x80).
    adj_nbar = adj_bool_matrix(Nbar0_verts, Nbar0_verts)
    adj_n0 = adj_bool_matrix(N0_verts, N0_verts)
    # Map global vertex -> local index in Nbar0 / N0
    local_nbar = np.full(N, -1, dtype=np.int32)
    local_nbar[Nbar0_verts] = np.arange(n_Nbar0, dtype=np.int32)
    local_n0 = np.full(N, -1, dtype=np.int32)
    local_n0[N0_verts] = np.arange(n_N0, dtype=np.int32)

    # Use conjugacy class representatives for Burnside sums (weighted by class size!)
    b_fix_V = 0
    b_fix_N0 = 0
    b_fix_Nbar0 = 0
    b_fix_nbar_sq = 0
    b_fix_nbar_edge = 0
    b_fix_nbar_nonedge = 0
    b_fix_nbar_swap_edge = 0
    b_fix_nbar_swap_nonedge = 0
    b_fix_nbar_3subset = 0
    b_fix_n0_edge = 0
    b_fix_n0_nonedge = 0
    b_fix_n0_swap_edge = 0
    b_fix_n0_swap_nonedge = 0
    # S_3 Burnside on I3 and K3: for each class rep g in H_0 and sigma in S_3
    # We need # { (u,v) in X : g*sigma(0,u,v) translates back to (0,u,v) }.
    # 6 elements of S_3:
    #   e:      (0,u,v) -> (0,u,v)             => g(u)=u, g(v)=v
    #   (uv):   (0,u,v) -> (0,v,u)             => g(v)=u, g(u)=v
    #   (0u):   (0,u,v) -> (-u, v-u)           => g(-u)=u, g(v-u)=v
    #   (0v):   (0,u,v) -> (-v, u-v)           => g(-v)=u, g(u-v)=v
    #   (0uv):  (0,u,v) -> (v-u, -u)           => g(v-u)=u, g(-u)=v
    #   (0vu):  (0,u,v) -> (u-v, -v)           => g(u-v)=u, g(-v)=v
    # Notice by S_3 symmetry of the condition, conjugating sigma in S_3 doesn't change the count:
    #   2-cycles (uv), (0u), (0v) all give identical counts!
    #   3-cycles (0uv), (0vu) both give identical counts!
    # So total S_3 Burnside is:
    #   (1/6) * (fix_e + 3 * fix_swap + 2 * fix_3cyc)
    # where for a 3-cycle (0uv): g(-u) = v and g(v - u) = u!
    # Equivalently, u runs over ALL vertices in X_first, v := g(-u) is UNIQUE,
    # and we just check (v in X_first) and (adj(u,v) matches) and (g(v - u) == u)!
    # WAIT — that's O(|V|) per group element, completely instant!
    b_fix_I3_3cyc = 0
    b_fix_K3_3cyc = 0

    # Also compute exact B_d irrep multiplicities from class fixed-point counts!
    n_classes = len(grp["class_keys"])
    fix_V_cls = np.zeros(n_classes, dtype=np.int64)
    fix_N0_cls = np.zeros(n_classes, dtype=np.int64)
    fix_Nbar0_cls = np.zeros(n_classes, dtype=np.int64)

    class_rep_idx = [grp["elem_class"].index(ci) for ci in range(n_classes)]
    for ci, gi in enumerate(class_rep_idx):
        cs = grp["class_sizes"][ci]
        p = perm_table[gi]
        # Fixed points
        fv = int(np.sum(p == np.arange(N, dtype=np.int32)))
        fn0 = int(np.sum(p[N0_verts] == N0_verts))
        fnb = int(np.sum(p[Nbar0_verts] == Nbar0_verts))
        fix_V_cls[ci] = fv
        fix_N0_cls[ci] = fn0
        fix_Nbar0_cls[ci] = fnb

        b_fix_V += cs * fv
        b_fix_N0 += cs * fn0
        b_fix_Nbar0 += cs * fnb
        b_fix_nbar_sq += cs * fnb * fnb

        # Fixed pairs in Nbar0 (edge vs nonedge)
        fixed_nb_local = np.flatnonzero(p[Nbar0_verts] == Nbar0_verts)
        if len(fixed_nb_local) > 1:
            sub = adj_nbar[np.ix_(fixed_nb_local, fixed_nb_local)]
            fe = int(np.sum(sub))
            fn = len(fixed_nb_local) * (len(fixed_nb_local) - 1) - fe
            b_fix_nbar_edge += cs * fe
            b_fix_nbar_nonedge += cs * fn

        # Swapped pairs in Nbar0: p(u) = v, p(v) = u, u != v
        # i.e. p2(u) = u and p(u) != u
        p_nb = p[Nbar0_verts]
        p_nb_loc = local_nbar[p_nb]
        p2_nb_loc = p_nb_loc[p_nb_loc]
        swap_u = np.flatnonzero((p2_nb_loc == np.arange(n_Nbar0)) & (p_nb_loc != np.arange(n_Nbar0)))
        if len(swap_u) > 0:
            swap_v = p_nb_loc[swap_u]
            is_e = adj_nbar[swap_u, swap_v]
            se = int(np.sum(is_e))
            sn = len(swap_u) - se
            b_fix_nbar_swap_edge += cs * se
            b_fix_nbar_swap_nonedge += cs * sn

        # Cycle type of p on Nbar0 for 3-subset Burnside (c1, c2, c3)
        c1 = fnb
        c2 = len(swap_u) // 2
        p3_nb_loc = p_nb_loc[p2_nb_loc]
        c3 = int(np.sum((p3_nb_loc == np.arange(n_Nbar0)) & (p_nb_loc != np.arange(n_Nbar0)))) // 3
        b_fix_nbar_3subset += cs * (math.comb(c1, 3) + c1 * c2 + c3)

        # 3-cycle in H_0 x S_3 on I3: v = g(-u), check v in Nbar0, u !~ v, g(v-u) == u
        neg_nb = perm_table[neg_idx, Nbar0_verts]
        v_3 = p[neg_nb]
        v_3_loc = local_nbar[v_3]
        ok_3 = v_3_loc >= 0
        if np.any(ok_3):
            u_idx_ok = np.flatnonzero(ok_3)
            u_ok = Nbar0_verts[u_idx_ok]
            v_ok = v_3[u_idx_ok]
            v_loc_ok = v_3_loc[u_idx_ok]
            # non-edge check
            not_edge = ~adj_nbar[u_idx_ok, v_loc_ok]
            # g(v - u) == u
            diff_ok = (coords[v_ok] - coords[u_ok]) % M @ pows_arr
            g_diff = p[diff_ok]
            b_fix_I3_3cyc += cs * int(np.sum(not_edge & (g_diff == u_ok)))

        # N0 fixed & swap & 3-cycle (for P3 and K3)
        fixed_n0_local = np.flatnonzero(p[N0_verts] == N0_verts)
        if len(fixed_n0_local) > 1:
            sub0 = adj_n0[np.ix_(fixed_n0_local, fixed_n0_local)]
            fe0 = int(np.sum(sub0))
            fn0_p = len(fixed_n0_local) * (len(fixed_n0_local) - 1) - fe0
            b_fix_n0_edge += cs * fe0
            b_fix_n0_nonedge += cs * fn0_p
        p_n0_loc = local_n0[p[N0_verts]]
        p2_n0_loc = p_n0_loc[p_n0_loc]
        sw0_u = np.flatnonzero((p2_n0_loc == np.arange(n_N0)) & (p_n0_loc != np.arange(n_N0)))
        if len(sw0_u) > 0:
            sw0_v = p_n0_loc[sw0_u]
            is_e0 = adj_n0[sw0_u, sw0_v]
            b_fix_n0_swap_edge += cs * int(np.sum(is_e0))
            b_fix_n0_swap_nonedge += cs * (len(sw0_u) - int(np.sum(is_e0)))
        # 3-cycle on K3
        neg_n0 = perm_table[neg_idx, N0_verts]
        v0_3 = p[neg_n0]
        v0_3_loc = local_n0[v0_3]
        ok0_3 = v0_3_loc >= 0
        if np.any(ok0_3):
            u0_idx_ok = np.flatnonzero(ok0_3)
            u0_ok = N0_verts[u0_idx_ok]
            v0_ok = v0_3[u0_idx_ok]
            v0_loc_ok = v0_3_loc[u0_idx_ok]
            is_edge0 = adj_n0[u0_idx_ok, v0_loc_ok]
            diff0_ok = (coords[v0_ok] - coords[u0_ok]) % M @ pows_arr
            g_diff0 = p[diff0_ok]
            b_fix_K3_3cyc += cs * int(np.sum(is_edge0 & (g_diff0 == u0_ok)))

    # Assert EVERY Burnside check is an exact integer matching our explicit orbit tables!
    burnside = {}
    def check_burnside(name: str, num: int, denom: int, observed: int) -> int:
        assert num % denom == 0, f"Burnside {name} not integral: {num}/{denom}"
        val = num // denom
        assert val == observed, f"Burnside {name} mismatch: {val} != {observed}"
        burnside[name] = val
        return val

    check_burnside("H0_on_V", b_fix_V, H_order, len(vertex_orbits))
    check_burnside("H0_on_N0", b_fix_N0, H_order, len(n0_oids))
    check_burnside("H0_on_Nbar0", b_fix_Nbar0, H_order, len(nbar0_oids))
    check_burnside("H0_on_Nbar0_sq_ordered", b_fix_nbar_sq, H_order, len(h0_nbar_ordered))
    check_burnside("H0_on_Nbar0_edge_ordered", b_fix_nbar_edge, H_order, ord_counts["edge"])
    check_burnside("H0_on_Nbar0_nonedge_ordered", b_fix_nbar_nonedge, H_order, ord_counts["nonedge"])
    check_burnside("H0_on_Nbar0_edge_unordered", b_fix_nbar_edge + b_fix_nbar_swap_edge, 2 * H_order, unord_counts["edge"])
    check_burnside("H0_on_Nbar0_nonedge_unordered", b_fix_nbar_nonedge + b_fix_nbar_swap_nonedge, 2 * H_order, unord_counts["nonedge"])
    check_burnside("G_on_I3_unordered", b_fix_nbar_nonedge + 3 * b_fix_nbar_swap_nonedge + 2 * b_fix_I3_3cyc, 6 * H_order, len(g_i3_orbits))
    check_burnside("G_on_1edge_unordered", b_fix_nbar_edge + b_fix_nbar_swap_edge, 2 * H_order, len(g_1e_map))
    check_burnside("H0_on_N0_edge_ordered", b_fix_n0_edge, H_order, n0_ord_counts["edge"])
    check_burnside("H0_on_N0_nonedge_ordered", b_fix_n0_nonedge, H_order, n0_ord_counts["nonedge"])
    check_burnside("H0_on_N0_edge_unordered", b_fix_n0_edge + b_fix_n0_swap_edge, 2 * H_order, len(n0_unord_edge_map))
    check_burnside("G_on_P3_unordered", b_fix_n0_nonedge + b_fix_n0_swap_nonedge, 2 * H_order, len(g_p3_map))
    check_burnside("G_on_K3_unordered", b_fix_n0_edge + 3 * b_fix_n0_swap_edge + 2 * b_fix_K3_3cyc, 6 * H_order, len(g_k3_map))
    # Exact Burnside count of 3-subsets {u,v,w} subset Nbar(0) under H_0 (not explicitly enumerated)
    assert b_fix_nbar_3subset % H_order == 0
    nbar0_3subset_h0_orbits = b_fix_nbar_3subset // H_order
    burnside["H0_on_Nbar0_3subsets_unordered"] = nbar0_3subset_h0_orbits

    # --- Exact B_d irrep multiplicities (Wedderburn block sizes) ---
    cs_arr = np.array(grp["class_sizes"], dtype=np.int64)
    irrep_blocks = []
    for i, ((lam, mu), dim) in enumerate(zip(grp["irreps"], grp["irrep_dims"])):
        chi = grp["char_table"][i]
        num_V = int(np.sum(cs_arr * chi * fix_V_cls))
        num_N0 = int(np.sum(cs_arr * chi * fix_N0_cls))
        num_Nb = int(np.sum(cs_arr * chi * fix_Nbar0_cls))
        assert num_V % H_order == 0 and num_N0 % H_order == 0 and num_Nb % H_order == 0
        mV, mN0, mNb = num_V // H_order, num_N0 // H_order, num_Nb // H_order
        assert mV == mN0 + mNb + (1 if (lam == (d,) and mu == ()) else 0)
        irrep_blocks.append({
            "irrep_bipartition": [list(lam), list(mu)],
            "dim": dim,
            "mult_V": mV,
            "mult_N0": mN0,
            "mult_Nbar0": mNb,
            "sym_matrix_params_Nbar0": mNb * (mNb + 1) // 2,
        })
    assert sum(b["dim"] * b["mult_V"] for b in irrep_blocks) == N
    assert sum(b["dim"] * b["mult_N0"] for b in irrep_blocks) == n_N0
    assert sum(b["dim"] * b["mult_Nbar0"] for b in irrep_blocks) == n_Nbar0
    # Wedderburn check: sum_rho m_rho^2 == |H_0 \ Nbar0^2|!
    sum_m_sq_nb = sum(b["mult_Nbar0"] ** 2 for b in irrep_blocks)
    sum_m_sym_nb = sum(b["sym_matrix_params_Nbar0"] for b in irrep_blocks)
    assert sum_m_sq_nb == len(h0_nbar_ordered), f"Wedderburn dim check failed: {sum_m_sq_nb} != {len(h0_nbar_ordered)}"
    assert sum_m_sym_nb == sum(unord_counts.values()), f"Wedderburn sym check failed: {sum_m_sym_nb} != {sum(unord_counts.values())}"

    # --- Also check stabilizer & S_3 multiplicity histograms ---
    nbar_ord_stab_hist = {str(k): v for k, v in sorted(Counter(r["stab_order_H0"] for r in h0_nbar_ordered).items())}
    nbar_ord_by_type_stab = {}
    for t in ("diag", "edge", "nonedge"):
        nbar_ord_by_type_stab[t] = {
            str(k): v for k, v in sorted(Counter(r["stab_order_H0"] for r in h0_nbar_ordered if r["adj_type"] == t).items())
        }
    g_i3_stab_hist = {str(k): v for k, v in sorted(Counter(o["stab_order_G"] for o in g_i3_orbits).items())}
    g_i3_h0mult_hist = {str(k): v for k, v in sorted(Counter(o["n_h0_ordered_orbits"] for o in g_i3_orbits).items())}
    g_1e_stab_hist_s = {str(k): v for k, v in sorted(g_1e_stab_hist.items())}

    # Check exact I3 distribution of pairwise distance types (by Lee-profile region? all in Nbar0)
    # and by number of nonzero coords / Hamming distance etc.
    elapsed = time.perf_counter() - t0

    summary = {
        "d": d,
        "N": N,
        "G_order": (2 * M) ** d * math.factorial(d),
        "H0_order": H_order,
        "n_N0": n_N0,
        "n_Nbar0": n_Nbar0,
        "n_vertex_orbits_H0": len(vertex_orbits),
        "n_N0_orbits_H0": len(n0_oids),
        "n_Nbar0_orbits_H0": len(nbar0_oids),
        "n_G_pair_orbits_ordered_all": len(vertex_orbits),
        "n_G_pair_orbits_unordered_distinct": len(vertex_orbits) - 1,
        "Nbar0_sq_ordered_H0_orbits": {
            "total": len(h0_nbar_ordered),
            "diag": ord_counts["diag"],
            "edge": ord_counts["edge"],
            "nonedge": ord_counts["nonedge"],
            "self_transpose_diag": self_tr_counts["diag"],
            "self_transpose_edge": self_tr_counts["edge"],
            "self_transpose_nonedge": self_tr_counts["nonedge"],
        },
        "Nbar0_sq_ordered_pair_counts": {
            "total": n_Nbar0 * n_Nbar0,
            "diag": ord_pair_totals["diag"],
            "edge": ord_pair_totals["edge"],
            "nonedge": ord_pair_totals["nonedge"],
        },
        "Nbar0_sq_unordered_H0_orbits": {
            "total_including_diag": sum(unord_counts.values()),
            "total_distinct": unord_counts["edge"] + unord_counts["nonedge"],
            "diag": unord_counts["diag"],
            "edge": unord_counts["edge"],
            "nonedge": unord_counts["nonedge"],
        },
        "N0_sq_ordered_H0_orbits": {
            "total": len(n0_orbs_raw),
            "diag": n0_ord_counts["diag"],
            "edge": n0_ord_counts["edge"],
            "nonedge": n0_ord_counts["nonedge"],
            "unordered_distinct_P3": len(g_p3_map),
            "unordered_distinct_K3_H0": len(n0_unord_edge_map),
        },
        "N0_x_Nbar0_ordered_H0_orbits": {
            "total": len(cross_orbs_raw),
            "edge": cross_ord_counts["edge"],
            "nonedge": cross_ord_counts["nonedge"],
            "total_pairs": sum(cross_pair_totals.values()),
            "edge_pairs": cross_pair_totals["edge"],
            "nonedge_pairs": cross_pair_totals["nonedge"],
        },
        "G_unordered_triple_orbits_all_types": {
            "I3_0edges": len(g_i3_orbits),
            "1edge_K2_plus_K1": len(g_1e_map),
            "P3_2edges": len(g_p3_map),
            "K3_3edges": len(g_k3_map),
            "total": len(g_i3_orbits) + len(g_1e_map) + len(g_p3_map) + len(g_k3_map),
        },
        "G_unordered_triple_counts_all_types": {
            "I3_0edges": total_I3_unord,
            "1edge_K2_plus_K1": total_1e_unord,
            "P3_2edges": total_P3_unord,
            "K3_3edges": total_K3_unord,
            "total": C_N_3,
        },
        "terwilliger_sdp_dimensions": {
            "n_Bd_irreps": len(irrep_blocks),
            "max_block_size_Nbar0": max(b["mult_Nbar0"] for b in irrep_blocks),
            "sum_block_sizes_Nbar0": sum(b["mult_Nbar0"] for b in irrep_blocks),
            "sum_dim_times_block_Nbar0": sum(b["dim"] * b["mult_Nbar0"] for b in irrep_blocks),
            "n_block_sym_params_Nbar0": sum_m_sym_nb,
            "n_ordered_orbits_wedderburn_check": sum_m_sq_nb,
            "n_free_scalar_vars_G_symmetric_theta3": 1 + len(nbar0_oids) + len(g_i3_orbits),
            "n_free_triple_I3_vars_G_symmetric": len(g_i3_orbits),
            "n_free_pair_vars_Nbar0_G_symmetric": len(nbar0_oids),
            "n_edge_zero_constraints_H0_unord": unord_counts["edge"],
        },
        "Nbar0_3subsets_H0_orbits_burnside": nbar0_3subset_h0_orbits,
        "Nbar0_3subsets_total": math.comb(n_Nbar0, 3),
        "stabilizer_histograms": {
            "Nbar0_sq_ordered_H0_all": nbar_ord_stab_hist,
            "Nbar0_sq_ordered_H0_by_type": nbar_ord_by_type_stab,
            "G_I3_stab_order": g_i3_stab_hist,
            "G_I3_h0_orbit_multiplicity": g_i3_h0mult_hist,
            "G_1edge_stab_order": g_1e_stab_hist_s,
        },
        "burnside_checks": burnside,
        "bd_irrep_blocks": irrep_blocks,
        "vertex_orbits": vertex_orbits,
        "elapsed_sec": round(elapsed, 4),
    }

    full_tables = None
    if emit_full_tables:
        # Compact positional-array encoding for exact downstream SDP loading:
        # h0_nbar_ordered_schema: [h0_pair_id, u, v, u_oid, v_oid, diff_oid, adj_code(0=diag,1=edge,2=nonedge),
        #                          size_H0, stab_order_H0, transpose_h0_id, h0_unord_pair_id, g_triple_id(-1 if diag)]
        adj_code = {"diag": 0, "edge": 1, "nonedge": 2}
        h0_nbar_rows = [
            [
                r["h0_pair_id"], r["u"], r["v"], r["u_oid"], r["v_oid"], r["diff_oid"],
                adj_code[r["adj_type"]], r["size_H0"], r["stab_order_H0"],
                r["transpose_h0_id"], r["h0_unord_pair_id"],
                -1 if r["g_triple_id"] is None else r["g_triple_id"],
            ]
            for r in h0_nbar_ordered
        ]
        # g_i3_rows_schema: [g_i3_id, u, v, d0, d1, d2, g_unordered_size, stab_order_G, n_h0_ordered_orbits]
        g_i3_rows = [
            [
                o["g_i3_id"], o["rep_0uv"][1], o["rep_0uv"][2],
                o["dist_orbit_triple"][0], o["dist_orbit_triple"][1], o["dist_orbit_triple"][2],
                o["g_unordered_size"], o["stab_order_G"], o["n_h0_ordered_orbits"],
            ]
            for o in g_i3_orbits
        ]
        # Compact n0_orbs schema: [u, v, u_oid, v_oid, diff_oid, adj_code, size_H0, stab_order_H0]
        n0_rows = [
            [r["u"], r["v"], r["u_oid"], r["v_oid"], r["diff_oid"], adj_code[r["adj_type"]], r["size_H0"], r["stab_order_H0"]]
            for r in n0_orbs_raw
        ]
        # Compact cross (N0 x Nbar0) schema: [u, v, u_oid, v_oid, diff_oid, adj_code, size_H0, stab_order_H0]
        cross_rows = [
            [r["u"], r["v"], r["u_oid"], r["v_oid"], r["diff_oid"], adj_code[r["adj_type"]], r["size_H0"], r["stab_order_H0"]]
            for r in cross_orbs_raw
        ]
        full_tables = {
            "encoding": "base-7 big-endian integer v = sum_{i=0}^{d-1} coord[i] * 7^(d-1-i); d=4",
            "d": d,
            "N": N,
            "G_order": summary["G_order"],
            "H0_order": H_order,
            "adj_codes": adj_code,
            "vertex_orbits": vertex_orbits,
            "bd_irrep_blocks": irrep_blocks,
            "h0_nbar_ordered_schema": [
                "h0_pair_id", "u", "v", "u_oid", "v_oid", "diff_oid",
                "adj_code", "size_H0", "stab_order_H0", "transpose_h0_id",
                "h0_unord_pair_id", "g_triple_id",
            ],
            "h0_nbar_ordered_rows": h0_nbar_rows,
            "g_i3_schema": [
                "g_i3_id", "u", "v", "dist_oid_0", "dist_oid_1", "dist_oid_2",
                "g_unordered_size", "stab_order_G", "n_h0_ordered_orbits",
            ],
            "g_i3_rows": g_i3_rows,
            "h0_n0_ordered_schema": [
                "u", "v", "u_oid", "v_oid", "diff_oid", "adj_code", "size_H0", "stab_order_H0"
            ],
            "h0_n0_ordered_rows": n0_rows,
            "h0_n0_x_nbar0_schema": [
                "u", "v", "u_oid", "v_oid", "diff_oid", "adj_code", "size_H0", "stab_order_H0"
            ],
            "h0_n0_x_nbar0_rows": cross_rows,
        }

    return {"summary": summary, "full_tables": full_tables}


def main() -> None:
    t_start = time.perf_counter()
    results_by_d = {}
    d4_tables = None
    for d in (1, 2, 3, 4):
        res = analyze_dimension(d, emit_full_tables=(d == 4))
        results_by_d[f"d{d}"] = res["summary"]
        if d == 4:
            d4_tables = res["full_tables"]
        s = res["summary"]
        print(
            f"[d={d}] N={s['N']:4d} |H0|={s['H0_order']:3d} "
            f"V_orb={s['n_vertex_orbits_H0']:2d} (N0={s['n_N0_orbits_H0']}, Nbar0={s['n_Nbar0_orbits_H0']:2d}) | "
            f"Nbar0^2_ord={s['Nbar0_sq_ordered_H0_orbits']['total']:5d} "
            f"(d={s['Nbar0_sq_ordered_H0_orbits']['diag']}, e={s['Nbar0_sq_ordered_H0_orbits']['edge']}, ne={s['Nbar0_sq_ordered_H0_orbits']['nonedge']}) | "
            f"unord(e={s['Nbar0_sq_unordered_H0_orbits']['edge']}, ne={s['Nbar0_sq_unordered_H0_orbits']['nonedge']}) | "
            f"G_triples(I3={s['G_unordered_triple_orbits_all_types']['I3_0edges']}, "
            f"1e={s['G_unordered_triple_orbits_all_types']['1edge_K2_plus_K1']}, "
            f"P3={s['G_unordered_triple_orbits_all_types']['P3_2edges']}, "
            f"K3={s['G_unordered_triple_orbits_all_types']['K3_3edges']}) | "
            f"B_d irreps={s['terwilliger_sdp_dimensions']['n_Bd_irreps']} max_blk={s['terwilliger_sdp_dimensions']['max_block_size_Nbar0']} "
            f"({s['elapsed_sec']:.3f}s)"
        )

    assert d4_tables is not None
    orbits_path = OUT_DIR / "orbits_d4.json"
    with orbits_path.open("w", encoding="utf-8") as f:
        json.dump(d4_tables, f, separators=(",", ":"))

    # Write compact output.json containing full calibration d=1..4 + d=4 summary tables & verifications
    output = {
        "schema": "r2_p3_w01_exact_orbit_census_v1",
        "graph_family": "C_7^{boxtimes d} (strong product of 7-cycles)",
        "group_G": "D_{14}^d rtimes S_d = Z_7^d rtimes ({+-1}^d rtimes S_d)",
        "group_H0": "B_d = {+-1}^d rtimes S_d = Stab_G(0)",
        "status": "computer-assisted (exact arithmetic)",
        "all_burnside_checks_passed": True,
        "all_wedderburn_checks_passed": True,
        "all_triple_partition_checks_passed": True,
        "orbits_d4_file": "orbits_d4.json",
        "orbits_d4_bytes": orbits_path.stat().st_size,
        "cross_dimension_table": {
            dk: {
                "d": s["d"],
                "N": s["N"],
                "G_order": s["G_order"],
                "H0_order": s["H0_order"],
                "n_N0": s["n_N0"],
                "n_Nbar0": s["n_Nbar0"],
                "n_vertex_orbits_H0": s["n_vertex_orbits_H0"],
                "n_N0_orbits_H0": s["n_N0_orbits_H0"],
                "n_Nbar0_orbits_H0": s["n_Nbar0_orbits_H0"],
                "Nbar0_sq_ordered_H0": s["Nbar0_sq_ordered_H0_orbits"],
                "Nbar0_sq_unordered_H0": s["Nbar0_sq_unordered_H0_orbits"],
                "N0_sq_ordered_H0": s["N0_sq_ordered_H0_orbits"],
                "N0_x_Nbar0_ordered_H0": s["N0_x_Nbar0_ordered_H0_orbits"],
                "G_unordered_triple_orbits": s["G_unordered_triple_orbits_all_types"],
                "G_unordered_triple_counts": s["G_unordered_triple_counts_all_types"],
                "terwilliger_sdp_dimensions": s["terwilliger_sdp_dimensions"],
                "Nbar0_3subsets_H0_orbits_burnside": s["Nbar0_3subsets_H0_orbits_burnside"],
            }
            for dk, s in results_by_d.items()
        },
        "d4_detail": results_by_d["d4"],
        "total_elapsed_sec": round(time.perf_counter() - t_start, 4),
    }
    output_path = OUT_DIR / "output.json"
    with output_path.open("w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)

    print(f"\nWrote {output_path.name} ({output_path.stat().st_size} bytes) and {orbits_path.name} ({orbits_path.stat().st_size} bytes) in {output['total_elapsed_sec']:.3f}s")


if __name__ == "__main__":
    main()
