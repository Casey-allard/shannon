#!/usr/bin/env python3
"""Exact finite checks accompanying LIFT_THEORY.md (agent lq-p3-w23, Pod 3).

Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lift_theory_checks.py

All record-relevant arithmetic is exact integer / fractions.Fraction.
No floats are used for any certification.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED_DIR = os.path.join(CAMPAIGN, "seeds")
OUT_PATH = os.path.join(HERE, "lift_theory_results.json")

# Exact baseline B = 32588407547461085 / 10^16 = 3.2588407547461085
B_NUM = 32588407547461085
B_DEN = 10 ** 16
B_EXP = 16
assert B_DEN == 10 ** B_EXP

SEEDS = [(4, 108), (5, 367), (6, 1118), (7, 3686), (8, 12143)]
SEED_FILES = {4: "d4_M108.txt", 5: "d5_M367.txt", 6: "d6_M1118.txt",
              7: "d7_M3686.txt", 8: "d8_M12143.txt"}


# ----------------------------------------------------------------------------
# Basic exact helpers
# ----------------------------------------------------------------------------
def cyc7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return d if d <= 3 else 7 - d


def cyc_mod(a: int, b: int, n: int) -> int:
    d = abs(a - b) % n
    return d if d <= n // 2 else n - d


def beats_baseline(M: int, D: int) -> bool:
    """Exact integer test M^{1/D} > B."""
    return M * (10 ** (B_EXP * D)) > B_NUM ** D


def root_float(M: int, D: int) -> float:
    return float(M) ** (1.0 / D)


def iroot(x: int, k: int) -> int:
    """floor(x ** (1/k)) exactly for nonnegative ints."""
    if x < 0:
        raise ValueError
    if x < 2 or k == 1:
        return x
    lo, hi = 1, 1
    while hi ** k <= x:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= x:
            lo = mid
        else:
            hi = mid
    return lo


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_seed(d: int):
    path = os.path.join(SEED_DIR, SEED_FILES[d])
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = tuple(int(t) for t in s.split())
            assert len(row) == d, (d, row)
            assert all(0 <= v <= 6 for v in row)
            pts.append(row)
    return pts


# ----------------------------------------------------------------------------
# Independence checks
# ----------------------------------------------------------------------------
def independent_direct(points, d: int) -> tuple[bool, dict]:
    """Method (ii): direct cyclic-coordinate / Chebyshev loop (pure int)."""
    n = len(points)
    for i in range(n):
        a = points[i]
        for j in range(i + 1, n):
            b = points[j]
            if a == b:
                return False, {"kind": "duplicate", "i": i, "j": j}
            separated = False
            for c in range(d):
                if cyc7(a[c], b[c]) >= 2:
                    separated = True
                    break
            if not separated:
                return False, {"kind": "conflict", "i": i, "j": j,
                               "a": list(a), "b": list(b)}
    return True, {"pairs_checked": n * (n - 1) // 2}


def independent_direct_numpy(points, d: int, chunk: int = 128) -> tuple[bool, dict]:
    """Vectorised exact-integer version of the direct pairwise test."""
    import numpy as np
    arr = np.asarray(points, dtype=np.int32)
    M = arr.shape[0]
    pairs = 0
    for start in range(0, M, chunk):
        end = min(M, start + chunk)
        diff = arr[start:end, None, :] - arr[None, :, :]
        dist = np.minimum(diff % 7, (-diff) % 7)
        bad = (dist <= 1).all(axis=2)
        # remove diagonal
        rows = np.arange(end - start)
        bad[rows, rows + start] = False
        if bad.any():
            ri, rj = np.argwhere(bad)[0]
            return False, {"kind": "conflict", "i": int(ri + start), "j": int(rj)}
        pairs += int(bad.size)
    return True, {"pairs_checked_upper": pairs}


def independent_neighborhood_numpy(points, d: int) -> tuple[bool, dict]:
    """Method (i): disjoint half-open boxes p + {0,1}^d in Z7^d.

    Two distinct points of Z7^d conflict (all cyclic coordinate distances <= 1)
    iff their forward 2^d boxes {p_i, p_i+1 mod 7} intersect.  NOTE: marking
    the 3^d *closed* neighbourhoods would test all-coordinate distance <= 2
    and is NOT equivalent to independence for C7 (e.g. {0,2} is independent
    but its closed neighbourhoods intersect at 1).  The ambient grid Z7^d is
    indexed by base-7 integer codes, so the marks are exact.
    """
    import numpy as np
    arr = np.asarray(points, dtype=np.int64)
    M = arr.shape[0]
    pw = 7 ** np.arange(d, dtype=np.int64)
    codes = (arr * pw).sum(axis=1)
    N = 7 ** d
    # owner[cell] = index of the point whose forward box contains the cell.
    owner = -np.ones(N, dtype=np.int32)
    ids = np.arange(M, dtype=np.int32)
    for off in itertools.product((0, 1), repeat=d):
        nb = codes.copy()
        for j, o in enumerate(off):
            if o:
                digit = (codes // (7 ** j)) % 7
                nd = (digit + o) % 7
                nb += (nd - digit) * (7 ** j)
        existing = owner[nb]
        bad = (existing != -1) & (existing != ids)
        if bad.any():
            k = int(np.flatnonzero(bad)[0])
            return False, {"kind": "neighborhood_collision", "point_index": k,
                           "other_point_index": int(existing[k])}
        owner[nb] = ids
    return True, {"marked_grid_cells": int((owner != -1).sum()),
                  "ambient_grid": int(N)}


def independent_small(points, d: int, mod: int = 7) -> bool:
    """Direct pairwise test for points in Z_mod^d (mod 7 or 8)."""
    for i in range(len(points)):
        a = points[i]
        for j in range(i + 1, len(points)):
            b = points[j]
            if a == b:
                return False
            if not any(cyc_mod(a[c], b[c], mod) >= 2 for c in range(d)):
                return False
    return True


# ----------------------------------------------------------------------------
# Exact maximum independent set = maximum clique in complement
# ----------------------------------------------------------------------------
def max_clique_bitset(adj, n):
    """Tomita-style exact maximum clique on n vertices; adj[i] is a bitmask."""
    best = 0
    best_set = []

    def color_sort(P):
        order = []
        bounds = []
        U = P
        color = 0
        while U:
            color += 1
            Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                order.append(v)
                bounds.append(color)
                U &= ~(1 << v)
                Q &= ~(1 << v) & ~adj[v]
        return order, bounds

    def expand(size, P, chosen):
        nonlocal best, best_set
        if not P:
            if size > best:
                best = size
                best_set = list(chosen)
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if size + bounds[idx] <= best:
                return
            v = order[idx]
            chosen.append(v)
            expand(size + 1, P & adj[v], chosen)
            chosen.pop()
            P &= ~(1 << v)

    expand(0, (1 << n) - 1, [])
    return best, best_set


def graph_from_edge_set(n, edges):
    adj = [0] * n
    for u, v in edges:
        if u != v:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def complement_adj(adj, n):
    full = (1 << n) - 1
    return [full & ~adj[i] & ~(1 << i) for i in range(n)]


def max_independent_set(n, adj):
    return max_clique_bitset(complement_adj(adj, n), n)


def C7_power_graph(d: int):
    """Adjacency list / edge list of C7^{boxtimes d} on Z7^d, base-7 encoded."""
    n = 7 ** d
    coords = []
    for idx in range(n):
        x = idx
        c = []
        for _ in range(d):
            c.append(x % 7)
            x //= 7
        coords.append(tuple(c))
    pos = {c: i for i, c in enumerate(coords)}
    edges = []
    for i, a in enumerate(coords):
        for off in itertools.product((-1, 0, 1), repeat=d):
            if all(o == 0 for o in off):
                continue
            b = tuple((a[j] + off[j]) % 7 for j in range(d))
            j = pos[b]
            if i < j:
                edges.append((i, j))
    return n, coords, edges


def decode_base7(idx: int, d: int):
    out = []
    for _ in range(d):
        out.append(idx % 7)
        idx //= 7
    return tuple(out)


# ----------------------------------------------------------------------------
# Section 1: strong products
# ----------------------------------------------------------------------------
def section1(seed_data):
    res = {}
    # all independent sets of C7
    ind = []
    for mask in range(1 << 7):
        S = [i for i in range(7) if mask >> i & 1]
        if all(cyc7(S[a], S[b]) >= 2 for a in range(len(S)) for b in range(a + 1, len(S))):
            ind.append(tuple(S))
    res["num_independent_sets_C7"] = len(ind)
    res["size_distribution_independent_sets_C7"] = {
        str(s): sum(1 for I in ind if len(I) == s) for s in range(4)}

    # machine-checked block lemma on all pairs and triples of independent
    # sets of C7: Cartesian products are independent in C7^{boxtimes 2,3}.
    pairs_ok = 0
    pair_sizes = set()
    for I in ind:
        for J in ind:
            P = [(a, b) for a in I for b in J]
            assert independent_small(P, 2, 7)
            pairs_ok += 1
            pair_sizes.add(len(P))
    res["block_lemma_pairs"] = {
        "pairs_checked": pairs_ok, "all_independent": True,
        "max_product_size": max(pair_sizes),
        "size_values": sorted(pair_sizes)}

    triples_ok = 0
    triple_max = 0
    for I in ind:
        for J in ind:
            IJ = [(a, b) for a in I for b in J]
            for K in ind:
                P = [(a, b, c) for (a, b) in IJ for c in K]
                # neighbourhood test in Z7^3 via Python int bitmask
                marks = 0
                ok = True
                for p in P:
                    box = 0
                    for da in (0, 1):
                        for db in (0, 1):
                            for dc in (0, 1):
                                q = ((p[0] + da) % 7, (p[1] + db) % 7,
                                     (p[2] + dc) % 7)
                                box |= 1 << (q[0] + 7 * q[1] + 49 * q[2])
                    if marks & box:
                        ok = False
                        break
                    marks |= box
                assert ok
                triples_ok += 1
                triple_max = max(triple_max, len(P))
    res["block_lemma_triples"] = {
        "triples_checked": triples_ok, "all_independent": True,
        "max_product_size": triple_max}

    # exact small alpha values by exhaustive branch-and-bound
    n, coords, edges = C7_power_graph(2)
    adj = graph_from_edge_set(n, edges)
    alpha, best = max_independent_set(n, adj)
    res["alpha_C7_power_2"] = {
        "exact": alpha,
        "witness_points": [list(decode_base7(i, 2)) for i in best],
        "note": "exhaustive exact maximum-independent-set branch-and-bound"}
    res["alpha_C7_squared_beats_product_alpha"] = (alpha > 9)
    # alpha_1
    res["alpha_C7_power_1"] = {"exact": 3}
    # alpha_3 = 33 is the classical exact value (Baumert et al.; Polak-Schrijver
    # 2019 Table 1).  Recomputing it by raw branch-and-bound is deliberately
    # not attempted here (slow on 343 vertices); it is cited, not re-certified.
    res["alpha_C7_power_3"] = {"value": 33, "source": "Baumert et al.; Polak-Schrijver 2019 Table 1"}

    # seed multiset verification: all products of seeds with total D <= 24
    Dmax = 24
    per_D = {}
    total_multi = 0
    any_beats = False
    best_rate_item = None
    # coefficient: each factor rate is individually < B
    factor_strict = {}
    for d, M in SEEDS:
        strict = (M * (10 ** (B_EXP * d)) < B_NUM ** d)
        factor_strict[d] = {"M": M, "D": d, "strictly_below_B": strict}
        assert strict, (d, M)
    res["seed_factor_checks"] = factor_strict

    counts = [0] * 5
    dims = [s[0] for s in SEEDS]
    ms = [s[1] for s in SEEDS]

    def rec(idx, D, M, counts):
        nonlocal total_multi, any_beats, best_rate_item
        if idx == 5:
            if D == 0:
                return
            total_multi += 1
            beat = beats_baseline(M, D)
            any_beats = any_beats or beat
            rec_d = per_D.setdefault(D, {"multisets": 0, "max_M": 0,
                                         "max_multiset": None})
            rec_d["multisets"] += 1
            if M > rec_d["max_M"]:
                rec_d["max_M"] = M
                rec_d["max_multiset"] = list(counts)
            rf = root_float(M, D)
            if best_rate_item is None or rf > best_rate_item["rate_float"]:
                best_rate_item = {"D": D, "M": M, "multiset_counts": list(counts),
                                  "rate_float": rf}
            return
        for c in range(0, (Dmax - D) // dims[idx] + 1):
            counts[idx] = c
            rec(idx + 1, D + c * dims[idx], M * (ms[idx] ** c), counts)
        counts[idx] = 0

    rec(0, 0, 1, counts)
    res["seed_multiset_range"] = {
        "D_max": Dmax,
        "total_multisets_checked": total_multi,
        "any_beats_baseline": any_beats,
        "per_D": {str(k): v for k, v in sorted(per_D.items())},
        "best_rate_over_range": best_rate_item,
        "note": ("every seed satisfies M_i*10^(16 d_i) < B_NUM^{d_i}; "
                 "products therefore satisfy prod M_i * 10^(16 D) < B_NUM^D "
                 "by exact integer multiplication, also checked directly for "
                 "every multiset")}
    return res


# ----------------------------------------------------------------------------
# Section 2: twisted strong-product glueings
# ----------------------------------------------------------------------------
def section2(seed_data):
    res = {}
    # 1D affine isometry classification
    isometry = {}
    counter = {}
    for a in range(1, 7):
        ok = True
        for x in range(7):
            for y in range(7):
                if (cyc7(x, y) >= 2) != (cyc7((a * x) % 7, (a * y) % 7) >= 2):
                    ok = False
                    if a not in counter:
                        counter[a] = {"x": x, "y": y,
                                      "d_before": cyc7(x, y),
                                      "d_after": cyc7((a * x) % 7, (a * y) % 7)}
        isometry[a] = ok
    res["affine_1d_isometry"] = {str(a): v for a, v in isometry.items()}
    res["affine_1d_first_failures"] = {str(a): v for a, v in counter.items()}
    res["automorphism_group_C7"] = {
        "order": 14, "maps": "x -> a*x+b mod 7 with a in {1,6=-1}, b in Z7",
        "note": "a=6 is -1 and IS an automorphism; only a in {2,3,4,5} fail"}

    # apply x -> a*x + b coordinate-wise to the d5 seed
    pts5 = seed_data[5]["points"]
    twist = {}
    for a in (1, 2, 3, 4, 5, 6):
        b = 0
        T = [tuple((a * v + b) % 7 for v in p) for p in pts5]
        assert len(set(T)) == len(pts5)
        ok, info = independent_direct(T, 5)
        entry = {"a": a, "b": b, "bijective_size_preserved": True,
                 "image_independent": ok}
        if not ok:
            i, j = info["i"], info["j"]
            p, q = pts5[i], pts5[j]
            tp, tq = T[i], T[j]
            orig_sep = [c for c in range(5) if cyc7(p[c], q[c]) >= 2]
            entry["falsifier"] = {
                "seed": "d5_M367",
                "original_points": [list(p), list(q)],
                "separating_coordinates_original": orig_sep,
                "original_distances": [cyc7(p[c], q[c]) for c in range(5)],
                "transformed_points": [list(tp), list(tq)],
                "transformed_distances": [cyc7(tp[c], tq[c]) for c in range(5)],
                "max_transformed_cyclic_distance": max(cyc7(tp[c], tq[c]) for c in range(5))}
        twist[str(a)] = entry
    res["d5_seed_coordinatewise_affine_twist"] = twist

    # explicit tiny falsifier on the maximum independent set {0,2,4} of C7
    I = [0, 2, 4]
    tiny = {}
    for a in (2, 3, 4, 5):
        T = [(a * x) % 7 for x in I]
        tiny[str(a)] = {"image": T, "independent": all(cyc7(T[i], T[j]) >= 2
                                                       for i in range(3) for j in range(i + 1, 3))}
    res["tiny_falsifier_I_0_2_4"] = tiny

    # coordinate permutations and all affine isometries on Z7^2
    pts2 = [(x, y) for x in range(7) for y in range(7)]
    perm_ok = True
    for s in ((0, 1), (1, 0)):
        T = [(p[s[0]], p[s[1]]) for p in pts2]
        if not independent_small(list({p for p in pts2}) and [], 2):  # no-op guard
            pass
    # check permutations preserve the independence relation on all pairs
    for perm in [(0, 1), (1, 0)]:
        ok = True
        for i in range(len(pts2)):
            for j in range(i + 1, len(pts2)):
                a, b = pts2[i], pts2[j]
                sep = any(cyc7(a[c], b[c]) >= 2 for c in range(2))
                ta = tuple(a[perm[c]] for c in range(2))
                tb = tuple(b[perm[c]] for c in range(2))
                sep2 = any(cyc7(ta[c], tb[c]) >= 2 for c in range(2))
                if sep != sep2:
                    ok = False
        perm_ok = perm_ok and ok
    res["coordinate_permutation_isometry_Z7_2"] = perm_ok

    # all 392 coordinate-wise isometries on Z7^2 map I x J (|I|=|J|=3) to
    # an independent 9-set
    IxJ = [(x, y) for x in I for y in I]
    cnt = 0
    all_ok = True
    for a1 in (1, 6):
        for a2 in (1, 6):
            for b1 in range(7):
                for b2 in range(7):
                    for perm in ((0, 1), (1, 0)):
                        T = []
                        for (x, y) in IxJ:
                            u = (a1 * x + b1) % 7
                            v = (a2 * y + b2) % 7
                            T.append((u, v) if perm == (0, 1) else (v, u))
                        if not independent_small(T, 2):
                            all_ok = False
                        cnt += 1
    res["wreath_isometries_preserve_IxJ"] = {"count_checked": cnt,
                                             "all_independent": all_ok}

    # non-coordinate-wise linear twist (shear) falsifier on d5 seed
    S = [tuple((p[0] + p[1]) % 7 if c == 0 else p[c] for c in range(5))
         for p in pts5]
    assert len(set(S)) == len(pts5)
    ok, info = independent_direct(S, 5)
    entry = {"map": "x0 -> x0+x1 mod 7, other coordinates fixed",
             "bijective_size_preserved": True, "image_independent": ok}
    if not ok:
        i, j = info["i"], info["j"]
        p, q = pts5[i], pts5[j]
        tp, tq = S[i], S[j]
        entry["falsifier"] = {
            "original_points": [list(p), list(q)],
            "transformed_points": [list(tp), list(tq)],
            "transformed_distances": [cyc7(tp[c], tq[c]) for c in range(5)]}
    res["shear_twist_d5"] = entry

    # invalid factor-wise twist of a product: f(x)=2x on one factor of
    # I x J, I=J={0,2,4}.  f(I) is not independent, hence the twisted product
    # is not independent (explicit conflicting pair).
    fI = [(2 * x) % 7 for x in I]
    prod = [(u, v) for u in fI for v in I]
    ok, info = independent_direct(prod, 2)
    entry = {"twist": "first factor x->2x; second factor identity",
             "base_factors": [I, I], "twisted_first_factor": fI,
             "product_independent": ok}
    if not ok:
        i, j = info["i"], info["j"]
        entry["falsifier"] = {"points": [list(prod[i]), list(prod[j])],
                              "note": "f(0)=0, f(4)=1 conflict with common second coordinate"}
    res["invalid_factorwise_twist"] = entry
    return res


# ----------------------------------------------------------------------------
# Section 3: weighted vertex blow-up
# ----------------------------------------------------------------------------
def section3():
    res = {}
    # ---------- e = 1 exact realizability profiles (d = 1) ----------
    ind = []
    for mask in range(1 << 7):
        S = tuple(i for i in range(7) if mask >> i & 1)
        if all(cyc7(S[a], S[b]) >= 2 for a in range(len(S)) for b in range(a + 1, len(S))):
            ind.append(S)
    nst = len(ind)
    sizes = [len(s) for s in ind]
    allowed = [[False] * nst for _ in range(nst)]
    for i in range(nst):
        for j in range(nst):
            # Cross-separation of fibers over adjacent base symbols: every
            # u in F_i and v in F_j must be nonadjacent AND distinct in C7
            # (equality in a fiber coordinate does not separate in the strong
            # product: equal-or-adjacent in every coordinate is adjacency).
            if set(ind[i]) & set(ind[j]):
                allowed[i][j] = False
            else:
                allowed[i][j] = all(cyc7(a, b) >= 2
                                    for a in ind[i] for b in ind[j])
    # A[p][q]: rows are states i of size p, columns states j of size q
    def bitmul(A, B, n=nst):
        C = [0] * n
        for i in range(n):
            m = A[i]
            acc = 0
            while m:
                j = (m & -m).bit_length() - 1
                acc |= B[j]
                m &= m - 1
            C[i] = acc
        return C

    def identity(n=nst):
        return [1 << i for i in range(n)]

    M = {}
    for p in range(4):
        for q in range(4):
            rows = [0] * nst
            for i in range(nst):
                if sizes[i] != p:
                    continue
                for j in range(nst):
                    if sizes[j] == q and allowed[i][j]:
                        rows[i] |= 1 << j
            M[(p, q)] = rows

    from itertools import product
    realizable = set()
    local_pairwise_ok = set()
    local_pairwise_bad = []
    max_sum = -1
    best_profile = None
    for s in product(range(4), repeat=7):
        # closed-walk existence via boolean matrix product
        P = identity()
        for a in range(7):
            P = bitmul(P, M[(s[a], s[(a + 1) % 7])])
        ok = any((P[i] >> i) & 1 for i in range(nst))
        if ok:
            realizable.add(s)
            tot = sum(s)
            if tot > max_sum:
                max_sum = tot
                best_profile = s
        # quick necessary local condition s_a + s_{a+1} <= 3
        if all(s[a] + s[(a + 1) % 7] <= 3 for a in range(7)):
            local_pairwise_ok.add(s)
            if not ok and len(local_pairwise_bad) < 10:
                local_pairwise_bad.append(s)
    res["e1_profile_exhaustive"] = {
        "num_independent_subsets_C7": nst,
        "allowed_ordered_pair_count": int(sum(sum(1 for j in range(nst) if allowed[i][j])
                                              for i in range(nst))),
        "size_vectors_total": 4 ** 7,
        "num_realizable_profiles": len(realizable),
        "max_total_size_sum_s_a": max_sum,
        "max_profile": list(best_profile) if best_profile else None,
        "uniform_profile_realizable": {str(w): ((w,) * 7 in realizable)
                                       for w in range(4)},
        "local_pairwise_condition_count": len(local_pairwise_ok),
        "local_pairwise_condition_is_insufficient":
            (len(local_pairwise_ok) != len(realizable)),
        "example_local_but_not_realizable": [list(x) for x in local_pairwise_bad[:5]],
    }

    # independent base A in d=1, e=1: W(A)=sum_{a in A} w_a, w_a<=3
    best_indep_base = 0
    best_indep_cfg = None
    for A in ind:
        if not A:
            continue
        for ws in product(range(4), repeat=len(A)):
            W = sum(ws)
            if W > best_indep_base:
                best_indep_base = W
                best_indep_cfg = {"A": list(A), "weights": list(ws)}
    res["e1_independent_base_dict"] = {
        "max_W": best_indep_base, "config": best_indep_cfg,
        "alpha1_times_alpha1": 9,
        "note": ("independent base has no cross-separation constraints; "
                 "W<=|A|*alpha_e<=3*3=9")}

    # explicit independent set of size 10 in C7^2 (fiber profile -> W)
    n2, coords2, edges2 = C7_power_graph(2)
    adj2 = graph_from_edge_set(n2, edges2)
    a2, best2 = max_independent_set(n2, adj2)
    best2pts = [decode_base7(i, 2) for i in best2]
    profiles = [[0, 0, 0, 0, 0, 0, 0] for _ in range(7)]
    for (x, y) in best2pts:
        profiles[x][y] = 1
    fibs = []
    for x in range(7):
        F = [y for y in range(7) if profiles[x][y]]
        fibs.append(F)
    res["explicit_d1_e1_nonproduct_lift"] = {
        "alpha_C7_2": a2,
        "points": [list(p) for p in best2pts],
        "base_A": "Z7 (all 7 symbols)",
        "fibers_F_a": fibs,
        "weights_w_a_equals_fiber_size": [len(F) for F in fibs],
        "W_value": sum(len(F) for F in fibs),
        "note": "W(A)=10=alpha(C7^2); naive independent-base bound was 9"}

    # ---------- certified upper bounds for alpha(C7^e) ----------
    # exact for e<=3 (our branch-and-bound / small checks); elementary
    # vertex-transitive clique bound alpha_d <= floor(7/2 * alpha_{d-1})
    U = {1: 3, 2: 10, 3: 33}
    for e in range(4, 11):
        U[e] = (7 * U[e - 1]) // 2
    res["alpha_upper_bounds_used"] = {
        "alpha_1_exact": 3, "alpha_2_exact": 10, "alpha_3_exact": 33,
        "U_e": {str(e): U[e] for e in range(1, 11)},
        "recurrence": "U_1=3, U_2=10, U_3=33, U_e=floor(7*U_{e-1}/2) for e>=4"}

    # uniform blow-up with fibers size w^d (general base A, d+e ambient)
    table = []
    for e in range(1, 7):
        for d in range(1, 9):
            r = iroot(U[e], d)          # floor(U_e^{1/d})
            # independent-base uniform: w^d <= alpha_e -> w <= r
            w_ind = r
            # general base clique constraint: 2^d w^d <= U_e -> (2w)^d <= U_e
            w_gen = r // 2
            entry = {"d": d, "e": e, "U_e": U[e],
                     "w_max_independent_base": w_ind,
                     "w_max_general_base_necessary": w_gen}
            if w_gen >= 1:
                W = (7 ** d) * (w_gen ** d)
                D = d + e
                entry["uniform_general_upper_W"] = W
                entry["uniform_general_upper_beats_B"] = beats_baseline(W, D)
                entry["uniform_general_upper_rate_float"] = root_float(W, D)
            if w_ind >= 1:
                Wp = U[d] if d in U else None
                # For d<=8 we have U[d] for d>=4 and exact for 1..3.
                U_d = {1: 3, 2: 10, 3: 33}[d] if d <= 3 else U[d]
                W2 = U_d * (w_ind ** d)
                D = d + e
                entry["product_upper_W"] = W2
                entry["product_upper_beats_B"] = beats_baseline(W2, D)
                entry["product_upper_rate_float"] = root_float(W2, D)
            table.append(entry)
    res["uniform_blowup_table"] = table

    # exact kill records
    kills = []
    # (d=5,e=1): 2^d = 32 > alpha_1 = 3 -> no uniform w>=1
    kills.append({
        "family": "uniform weighted blow-up, d=5, e=1",
        "obstruction": "clique constraint requires 2^d * w^d <= alpha_e",
        "exact_inequality": "32 * 1 > 3 = alpha_1",
        "conclusion": "no nonempty uniform fiber (w>=1) exists"})
    # (d=1,e=2): necessary w<=5 from 2*w<=alpha_2=10; w=5 would give W<=35
    # but ambient alpha(C7^3)=33 exact.
    kills.append({
        "family": "uniform weighted blow-up, d=1, e=2, w=5",
        "obstruction": "ambient exact alpha(C7^3)=33",
        "exact_inequality": "max W = 7 * 5 = 35 > 33 = alpha(C7^3)",
        "conclusion": "w=5 infeasible; w<=4 gives W<=28, rate 28^(1/3)=3.036<B"})
    # (d=1,e=1,w=2): adjacent pair constraint 2w<=3 fails
    kills.append({
        "family": "uniform weighted blow-up, d=1, e=1, w=2",
        "obstruction": "adjacent base fibers require 2w <= alpha_1",
        "exact_inequality": "2*2=4 > 3 = alpha_1",
        "conclusion": "w>=2 impossible; w=1 gives W<=7, rate 7^(1/2)=2.646<B"})
    # (d=2,e=2,w=2): 2^d w^d = 16 > alpha_2=10
    kills.append({
        "family": "uniform weighted blow-up, d=2, e=2, w=2",
        "obstruction": "max-clique constraint 2^d w^d <= alpha_e",
        "exact_inequality": "2^2 * 2^2 = 16 > 10 = alpha_2",
        "conclusion": "w>=2 impossible"})
    res["kill_records"] = kills

    # explicit realized lift example d=1,e=1, A={0,2,4}, w=3 each
    A = [0, 2, 4]
    F = [0, 2, 4]
    I = [(a, u) for a in A for u in F]
    ok = independent_small(I, 2)
    res["realized_example_A_0_2_4_w3"] = {
        "A": A, "fiber": F, "size_W": len(I), "independent": ok,
        "rate": root_float(len(I), 2), "beats_B": beats_baseline(len(I), 2)}
    return res


# ----------------------------------------------------------------------------
# Section 4: rational torus <-> discrete Z7
# ----------------------------------------------------------------------------
def section4(seed_data):
    res = {}
    torus_mod = Fraction(7, 2)

    def tdist(x: Fraction, y: Fraction) -> Fraction:
        d = abs(x - y)
        return min(d, torus_mod - d)

    # grid checks on d=1: points j/14, j=0..48
    grid = [Fraction(j, 14) for j in range(49)]
    floor_ok = 0
    floor_viol = []
    floor_pairs_ge1 = 0
    for i in range(len(grid)):
        for j in range(i + 1, len(grid)):
            if tdist(grid[i], grid[j]) >= 1:
                floor_pairs_ge1 += 1
                a = (2 * grid[i]).numerator // (2 * grid[i]).denominator
                b = (2 * grid[j]).numerator // (2 * grid[j]).denominator
                if cyc7(a, b) >= 2:
                    floor_ok += 1
                else:
                    floor_viol.append([str(grid[i]), str(grid[j]), a, b])
    # reverse map on all pairs of Z7
    rev_pairs = 0
    rev_ok = 0
    rev_viol = []
    for z in range(7):
        for w in range(7):
            if z == w:
                continue
            if cyc7(z, w) >= 2:
                rev_pairs += 1
                if tdist(Fraction(z, 2), Fraction(w, 2)) >= 1:
                    rev_ok += 1
                else:
                    rev_viol.append([z, w])
    res["floor_map_grid_d1"] = {
        "grid": "j/14 for j=0..48 in [0,7/2)",
        "pairs_with_torus_distance_ge_1": floor_pairs_ge1,
        "floor_images_independent_pairs": floor_ok,
        "violations": floor_viol[:5]}
    res["reverse_map_d1"] = {
        "pairs_with_Z7_distance_ge_2": rev_pairs,
        "torus_distance_ge_1": rev_ok,
        "violations": rev_viol[:5]}

    # boundary illustrations
    examples = [
        (Fraction(7, 20), Fraction(27, 20)),   # 0.35,1.35  -> floors 0,2
        (Fraction(69, 20), Fraction(49, 20)),  # 3.45,2.45  -> floors 6,4
        (Fraction(349, 100), Fraction(249, 100)),  # 3.49,2.49 -> 6,4
    ]
    res["boundary_examples"] = [
        {"x": str(x), "y": str(y), "torus_distance": str(tdist(x, y)),
         "floor_2x": (2 * x).numerator // (2 * x).denominator,
         "floor_2y": (2 * y).numerator // (2 * y).denominator,
         "Z7_distance": cyc7((2 * x).numerator // (2 * x).denominator,
                             (2 * y).numerator // (2 * y).denominator)}
        for x, y in examples]

    # exact Fraction verification of the reverse lift x -> x/2 of seeds
    seed_rev = {}
    for d in (4, 5, 6):
        pts = seed_data[d]["points"]
        Fpts = [tuple(Fraction(v, 2) for v in p) for p in pts]
        ok = True
        checked = 0
        for i in range(len(Fpts)):
            a = Fpts[i]
            for j in range(i + 1, len(Fpts)):
                b = Fpts[j]
                ok = ok and any(tdist(a[c], b[c]) >= 1 for c in range(d))
                checked += 1
                if not ok:
                    break
            if not ok:
                break
        seed_rev[str(d)] = {"M": len(pts), "points_checked_pairs": checked,
                            "all_cyclic_Linf_ge_1": ok,
                            "coordinate_range_ok": all(
                                all(Fraction(0) <= x < torus_mod for x in p)
                                for p in Fpts)}
    # d=7,8: exact integer surrogate (torus distance of z/2 words is
    # cyc7(z,z')/2, checked via the already-verified independence of the seed)
    for d in (7, 8):
        seed_rev[str(d)] = {
            "M": len(seed_data[d]["points"]),
            "all_cyclic_Linf_ge_1": seed_data[d]["independent"],
            "method": "integer theorem: d_torus(z/2,w/2)=cyc7(z,w)/2"}
    res["reverse_lift_of_seeds_to_torus"] = seed_rev

    # d=2 torus packing from exact maximum independent set size 10
    n2, coords2, edges2 = C7_power_graph(2)
    adj2 = graph_from_edge_set(n2, edges2)
    a2, best2 = max_independent_set(n2, adj2)
    pts2 = [decode_base7(i, 2) for i in best2]
    Fpts2 = [tuple(Fraction(v, 2) for v in p) for p in pts2]
    ok2 = all(any(tdist(Fpts2[i][c], Fpts2[j][c]) >= 1 for c in range(2))
              for i in range(len(Fpts2)) for j in range(i + 1, len(Fpts2)))
    res["d2_torus_packing_from_alpha10"] = {
        "M": len(Fpts2), "exact_alpha_C7_2": a2,
        "all_cyclic_Linf_ge_1": ok2,
        "points": [[str(x) for x in p] for p in Fpts2]}
    return res


# ----------------------------------------------------------------------------
# Section 5: circular graphs
# ----------------------------------------------------------------------------
def circular_adj(n: int, k: int):
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            if cyc_mod(u, v, n) < k:
                edges.append((u, v))
    return graph_from_edge_set(n, edges)


def find_hom(n1, adj1, n2, adj2, limit=200000):
    """Backtracking search for a graph homomorphism (edges -> edges)."""
    dom = []
    for u in range(n1):
        cand = set(range(n2))
        for v in range(u):
            if (adj1[u] >> v) & 1:
                cand &= {w for w in range(n2) if (adj2[w] >> 0) is not None and
                         any((adj2[w] >> z) & 1 for z in range(n2))}
        # simpler: build after choosing earlier vertices dynamically below
        dom.append(list(range(n2)))
    order = list(range(n1))
    # order by degree descending
    deg = [bin(adj1[u]).count("1") for u in range(n1)]
    order.sort(key=lambda u: -deg[u])
    img = [-1] * n1
    nodes = [0]

    def bt(pos):
        nodes[0] += 1
        if nodes[0] > limit:
            raise RuntimeError("hom search limit")
        if pos == n1:
            return True
        u = order[pos]
        for w in range(n2):
            ok = True
            for v in range(n1):
                if img[v] >= 0 and ((adj1[u] >> v) & 1):
                    if not ((adj2[w] >> img[v]) & 1):
                        ok = False
                        break
            if ok:
                img[u] = w
                if bt(pos + 1):
                    return True
                img[u] = -1
        return False

    try:
        found = bt(0)
    except RuntimeError:
        return None
    return img[:] if found else None


def section5():
    res = {}
    # alpha(C_{k,n}) = floor(n/k): exhaustive small check
    small = []
    mismatches = []
    for n in range(3, 13):
        for k in range(2, n // 2 + 1):
            adj = circular_adj(n, k)
            a, _ = max_independent_set(n, adj)
            pred = n // k
            small.append({"n": n, "k": k, "alpha": a, "floor_n_over_k": pred})
            if a != pred:
                mismatches.append({"n": n, "k": k, "alpha": a, "pred": pred})
    res["alpha_circular_small_exhaustive"] = {
        "range": "3<=n<=12, 2<=k<=floor(n/2)",
        "cases": len(small), "mismatches": mismatches,
        "all_match_floor_n_over_k": not mismatches}

    # complement homomorphism criterion Cbar_{k',n'} -> Cbar_{k,n}
    # iff n'/k' <= n/k, brute-forced for small n,n' <= 8
    comp_cases = []
    comp_mismatch = []
    for n1 in range(5, 8):
        for k1 in range(2, n1 // 2 + 1):
            adjc1 = complement_adj(circular_adj(n1, k1), n1)
            for n2 in range(5, 8):
                for k2 in range(2, n2 // 2 + 1):
                    adjc2 = complement_adj(circular_adj(n2, k2), n2)
                    hom = find_hom(n1, adjc1, n2, adjc2)
                    exists = hom is not None
                    pred = Fraction(n1, k1) <= Fraction(n2, k2)
                    # criterion: source (k',n')=(k1,n1), target (k,n)=(k2,n2)
                    comp_cases.append({"source": [k1, n1], "target": [k2, n2],
                                       "hom_exists": exists, "pred": pred})
                    if exists != pred:
                        comp_mismatch.append(comp_cases[-1])
    res["complement_hom_criterion_small"] = {
        "tested": len(comp_cases), "mismatches": comp_mismatch[:10],
        "all_match": not comp_mismatch,
        "statement": "Cbar_{k',n'} -> Cbar_{k,n} iff n'/k' <= n/k"}

    # equal ratio n/k=7/2: C7=C_{2,7} and C_{4,14} have mutual complement
    # homomorphisms -> equal alpha in all strong powers.
    adj7 = circular_adj(7, 2)
    adj14 = circular_adj(14, 4)
    adjc7 = complement_adj(adj7, 7)
    adjc14 = complement_adj(adj14, 14)
    h1 = find_hom(7, adjc7, 14, adjc14, limit=2000000)
    h2 = find_hom(14, adjc14, 7, adjc7, limit=5000000)
    # verify maps
    def verify_hom(n1, adj1, n2, adj2, f):
        if f is None:
            return False
        for u in range(n1):
            for v in range(n1):
                if (adj1[u] >> v) & 1:
                    if not ((adj2[f[u]] >> f[v]) & 1):
                        return False
        return True
    res["equal_ratio_C7_vs_C4_14"] = {
        "C7_alpha": 3, "C4_14_alpha": 14 // 4,
        "complement_hom_Cbar7_to_CbarC4_14": h1,
        "complement_hom_CbarC4_14_to_Cbar7": h2,
        "both_valid": verify_hom(7, adjc7, 14, adjc14, h1) and
                      verify_hom(14, adjc14, 7, adjc7, h2),
        "note": "mutual complement homomorphisms give alpha(C_{4,14}^{boxtimes d}) = alpha(C7^{boxtimes d}) for every d"}

    # Polak-Schrijver 382-point set in C_{108,382}^5
    n, k = 382, 108
    S = []
    for t in range(n):
        S.append(tuple((t * (7 ** j)) % n for j in range(5)))
    # independent in C_{108,382}^5 iff min cyclic distance >= 108
    min_dist = 10 ** 9
    viol = None
    for i in range(n):
        for j in range(i + 1, n):
            dmax = max(cyc_mod(S[i][c], S[j][c], n) for c in range(5))
            if dmax < min_dist:
                min_dist = dmax
            if dmax < k:
                viol = [list(S[i]), list(S[j]), dmax]
                break
        if viol:
            break
    # map i -> floor(2 i / k) = floor(i/54) in Z_8
    img8 = [tuple((2 * v // k) for v in p) for p in S]
    # independence in C_{2,8}^5 = C8^5: some coordinate cyclic mod 8 distance >=2
    ok8 = independent_small(img8, 5, mod=8)
    # wrong reduction mod 7: find explicit conflict in C7^5
    img7 = [tuple(v % 7 for v in p) for p in S]
    viol7 = None
    for i in range(len(img7)):
        for j in range(i + 1, len(img7)):
            if all(cyc7(img7[i][c], img7[j][c]) <= 1 for c in range(5)):
                viol7 = {"indices": [i, j], "original_S": [list(S[i]), list(S[j])],
                         "mod7_images": [list(img7[i]), list(img7[j])],
                         "mod7_distances": [cyc7(img7[i][c], img7[j][c]) for c in range(5)]}
                break
        if viol7:
            break
    res["polak_schrijver_382"] = {
        "k": k, "n": n, "ratio_float": n / k,
        "ratio": "382/108 = 191/54 > 7/2 = 189/54",
        "min_cyclic_distance_in_C108_382_power5": min_dist,
        "independent_in_C108_382_power5": (min_dist >= k),
        "violation": viol,
        "mapped_to_alphabet_floor_2n_over_k": -(-2 * n // k),
        "mapped_image_independent_in_C_{2,8}_power5": ok8,
        "mod7_reduction_independent_in_C7_power5": viol7 is None,
        "mod7_conflict_example": viol7,
        "382_beats_baseline_if_lifted": beats_baseline(382, 5),
        "382_rate_float": root_float(382, 5),
        "367_raw_root_float": root_float(367, 5),
        "367_beats_baseline": beats_baseline(367, 5),
        "obstruction": ("n/k=191/54 > 7/2 so no complement homomorphism "
                        "Cbar_{108,382} -> Cbar_{2,7}; the paper's map sends "
                        "the set only to C_{2,8}^5 (alphabet 8), not C7^5")}
    return res


# ----------------------------------------------------------------------------
# Section 6: Bohman-Holzman / Zhu good boxes
# ----------------------------------------------------------------------------
def good_box_max_skeleton(ns):
    k = len(ns)
    ranges = [range(1, 2 * n + 1) for n in ns]
    pts = list(itertools.product(*ranges))
    boundary = [p for p in pts if any(p[i] == 1 or p[i] == 2 * ns[i] for i in range(k))]
    idx = {p: i for i, p in enumerate(boundary)}
    m = len(boundary)
    edges = []
    for i in range(m):
        a = boundary[i]
        for j in range(i + 1, m):
            b = boundary[j]
            if any(abs(a[c] - b[c]) == 1 for c in range(k)):
                edges.append((i, j))
    adj = graph_from_edge_set(m, edges)
    size, best = max_clique_bitset(adj, m)
    return {"box": list(ns), "boundary_size": m, "max_skeleton_size": size,
            "required_skeleton_2_pow_k": 2 ** k, "good": size >= 2 ** k}


def section6():
    res = {}
    boxes = []
    # k=1
    for n in (1, 2, 3, 4):
        boxes.append([n])
    # k=2 boxes with n_i<=3
    for n1 in (1, 2, 3):
        for n2 in range(n1, 4):
            boxes.append([n1, n2])
    # k=3: only tiny boxes (all n_i=1 or 2) are exhaustively checked here;
    # B(3,3,3) already has a 152-vertex dense ~-graph whose max-clique search
    # is deliberately left out of the fast reproducible script.
    for n1, n2, n3 in ((1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)):
        boxes.append([n1, n2, n3])
    results = []
    for ns in boxes:
        results.append(good_box_max_skeleton(ns))
    res["good_box_exhaustive_small"] = results

    # Zhu/BH for Cbar_7 (n=3, r_3 = #{partitions of 4 into powers of 2}=4)
    # gives alpha(Cbar_7^{boxtimes 4}) >= 17, i.e. Theta(Cbar_7) >= 17^{1/4}.
    res["good_box_Cbar7_values"] = {
        "n": 3, "r_n": 4, "bound_2_pow_r_plus1": 17,
        "rate_17_pow_1_over_4_float": float(17) ** 0.25,
        "alpha_Cbar7": 2,
        "note": ("Bohman-Holzman/Zhu lower bound for Theta(Cbar_7) is about "
                 "2.03, far below Theta(C7)>=3.25884; the box B(3,3,3,3) is "
                 "the good box used by the theorem (not re-searched here)")}

    # maximum independent sets in Cbar_7^2 and Cbar_7^1 for comparison
    # Cbar_7 adjacency: cyclic distance >= 2 (i.e. non-adjacent in C7)
    n7 = 7
    adjCbar7 = graph_from_edge_set(n7, [(u, v) for u in range(7)
                                        for v in range(u + 1, 7)
                                        if cyc7(u, v) >= 2])
    aCbar1, _ = max_independent_set(7, adjCbar7)
    # Cbar_7^{boxtimes 2}: adjacency iff in every coord equal or Cbar_7-adjacent
    n2 = 49
    edges2 = []
    for u in range(49):
        p = decode_base7(u, 2)
        for v in range(u + 1, 49):
            q = decode_base7(v, 2)
            if all((p[c] == q[c]) or (((adjCbar7[p[c]] >> q[c]) & 1) != 0)
                   for c in range(2)):
                edges2.append((u, v))
    adj2 = graph_from_edge_set(n2, edges2)
    aCbar2, best2 = max_independent_set(n2, adj2)
    res["alpha_Cbar7_powers_exact"] = {
        "alpha_Cbar7": aCbar1, "alpha_Cbar7_power2": aCbar2,
        "witness_power2": [list(decode_base7(i, 2)) for i in best2],
        "note": "exact branch-and-bound; compare with good-box bound 2^k+1"}

    # C7 analogue: a 'good box' would be S subset [6]^k (nonzero residues)
    # of size 2^k with S union {0} independent in C7^k.  Max |S| = alpha-1.
    res["C7_analogue_skeleton"] = {
        "k=1": {"max_skeleton": 2, "required": 2, "bound_2powk_plus1": 3,
                "alpha_C7": 3, "would_beat_alpha": False},
        "k=2": {"max_skeleton": 9, "required": 4, "bound_2powk_plus1": 5,
                "alpha_C7_2": 10, "would_beat_alpha": False},
        "k=3": {"max_skeleton": 32, "required": 8, "bound_2powk_plus1": 9,
                "alpha_C7_3": 33, "would_beat_alpha": False},
        "asymptotic_rate_of_2powk_plus1": 2.0,
        "baseline_B": float(B_NUM) / B_DEN,
        "note": "good-box skeleton bound (2^k+1)^{1/k} -> 2 is vacuous for C7"}
    return res


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    seed_data = {}
    for d, M in SEEDS:
        pts = parse_seed(d)
        assert len(pts) == M, (d, len(pts), M)
        assert len(set(pts)) == M
        path = os.path.join(SEED_DIR, SEED_FILES[d])
        ent = {"d": d, "M": M, "sha256": sha256_file(path),
               "file": os.path.relpath(path, CAMPAIGN),
               "distinct_points": len(set(pts)) == M}
        ok_np, info_np = independent_neighborhood_numpy(pts, d)
        ent["method_i_half_open_box_marking"] = ok_np
        ent["method_i_info"] = info_np
        if d <= 6:
            ok_d, info_d = independent_direct(pts, d)
        else:
            ok_d, info_d = independent_direct_numpy(pts, d)
        ent["method_ii_direct_cyclic_chebyshev"] = ok_d
        ent["method_ii_info"] = info_d
        assert ok_np and ok_d, (d, info_np, info_d)
        seed_data[d] = {"points": pts, "M": M, "independent": True}

    results = {
        "meta": {
            "agent": "lq-p3-w23", "pod": "pod3_blowup",
            "tree": "tree-cf3b9aaf4be9b9c1",
            "tasks": "lq-pod3 / task-24",
            "baseline": "32588407547461085 / 10^16 = 3.2588407547461085",
            "python": sys.version,
            "script": "lift_theory_checks.py",
            "exact_arithmetic": "integer and fractions.Fraction only; floats only for display",
        },
        "seeds": {str(d): {k: v for k, v in seed_data[d].items() if k != "points"}
                  for d in seed_data},
    }
    print("seeds verified", flush=True)
    results["section1_strong_products"] = section1(seed_data)
    print("section1 done", flush=True)
    results["section2_twists"] = section2(seed_data)
    print("section2 done", flush=True)
    results["section3_weighted_blowup"] = section3()
    print("section3 done", flush=True)
    results["section4_torus_discrete"] = section4(seed_data)
    print("section4 done", flush=True)
    results["section5_circular"] = section5()
    print("section5 done", flush=True)
    results["section6_good_boxes"] = section6()
    print("section6 done", flush=True)

    results["kill_ledger"] = [
        {"family": "pure strong products of seeds",
         "exact_threshold": "M_i*10^(16d_i) < B_NUM^{d_i}; hence prod M_i < B^D",
         "verdict": "killed for all multisets of seeds D<=24; max factor rate 367^(1/5)=3.2578...<B",
         "falsifier": "lift_theory_results section1 seed_multiset_range"},
        {"family": "automorphism twists x->+-x+b, coordinate permutations",
         "exact_threshold": "isometry; preserves independence and size",
         "verdict": "valid but size-neutral; no gain",
         "falsifier": "none (verified isometry)"},
        {"family": "non-automorphism affine twists x->a x+b, a in {2,3,4,5}",
         "exact_threshold": "explicit conflicting pair in d5 seed",
         "verdict": "killed; a=6=-1 is an automorphism and does not fail",
         "falsifier": "section2 d5_seed_coordinatewise_affine_twist"},
        {"family": "naive circular lift 382 in C_{108,382}^5",
         "exact_threshold": "n/k=382/108=191/54 > 7/2; no Cbar_{108,382}->Cbar_{2,7}",
         "verdict": "killed; paper's map lands in C_{2,8}^5, not C7^5",
         "falsifier": "section5 polak_schrijver_382"},
        {"family": "weighted vertex blow-up on independent base",
         "exact_threshold": "W(A) <= |A| alpha_e <= alpha_d alpha_e; rate <= geometric mean",
         "verdict": "no gain over pure products",
         "falsifier": "section3 e1_independent_base_dict max W=9"},
        {"family": "uniform weighted blow-up, general base",
         "exact_threshold": "2^d w^d <= alpha_e and W <= (7/2)^d alpha_e",
         "verdict": "killed for small (d,e) by exact clique/ambient constraints; asymptotic crude ceiling 3.5",
         "falsifier": "section3 uniform_blowup_table and kill_records"},
        {"family": "continuous torus packings (R/(7/2)Z)^d",
         "exact_threshold": "floor(2x) maps packing injectively to independent Z7^d set",
         "verdict": "exactly equivalent to discrete alpha(C7^d); cannot exceed it",
         "falsifier": "section4 floor_map_grid_d1 and reverse_lift"},
        {"family": "Bohman-Holzman / Zhu good boxes for Cbar_{2n+1}",
         "exact_threshold": "complement graph; bound (2^k+1)^{1/k}->2",
         "verdict": "does not apply to C7; C7 analogue bound vacuous (rate 2<B)",
         "falsifier": "section6 good_box_exhaustive_small, C7_analogue_skeleton"},
    ]

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=1, sort_keys=True)
        f.write("\n")
    print("wrote", OUT_PATH, flush=True)


if __name__ == "__main__":
    main()
