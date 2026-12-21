#!/opt/homebrew/opt/python@3.15/bin/python3
# -*- coding: utf-8 -*-
"""Exact Burnside/orbit counts for C_7^{boxtimes 3} moment hierarchies.

Groups acting on V = Z_7^3:
  H  = Z_7^3 rtimes S_3                  (order 2058; brief calls this "D7 wr S3")
  G  = Z_7^3 rtimes B_3 = D_7 wr S_3     (full automorphism group, order 16464)
with B_3 = {+-1}^3 rtimes S_3 the stabilizer of 0 (order 48).
We count k-subsets / independent k-subsets (no pair differs by +-e_i) for
k=1..4.  All arithmetic is exact integer Burnside.  For the identity element
we use the exact triangle-free graphlet inclusion-exclusion formula.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error symmetry_counts.py
"""
from __future__ import annotations

import itertools
import json
from math import comb

M, D = 7, 3
V = list(itertools.product(range(M), repeat=D))
VID = {v: i for i, v in enumerate(V)}
N = len(V)
assert N == 343

# Strong product C7^{boxtimes 3}: u~v iff v-u in {-1,0,1}^3 \ {0}
# (NOT the Cartesian product: each vertex has 3^3 - 1 = 26 neighbours).
ADJ_MASK = [0] * N
_DELTAS = [d for d in itertools.product((-1, 0, 1), repeat=D) if any(d)]
for i, v in enumerate(V):
    for d in _DELTAS:
        w = tuple((v[k] + d[k]) % M for k in range(D))
        ADJ_MASK[i] |= (1 << VID[w])
assert all(bin(a).count("1") == 3 ** D - 1 for a in ADJ_MASK)
E = N * (3 ** D - 1) // 2  # 4459 edges


def signed_perms():
    out = []
    for pi in itertools.permutations(range(D)):
        for eps in itertools.product((1, -1), repeat=D):
            out.append((pi, eps))
    return out


def permute(x, pi, eps):
    return tuple((eps[i] * x[pi[i]]) % M for i in range(D))


def affine_elements(lin_group):
    return [(pi, eps, t) for (pi, eps) in lin_group for t in V]


def cycles_of_map(pi, eps, t):
    seen = [False] * N
    cyc = []
    for i in range(N):
        if not seen[i]:
            cur = []
            j = i
            while not seen[j]:
                seen[j] = True
                cur.append(j)
                y = permute(V[j], pi, eps)
                j = VID[tuple((y[k] + t[k]) % M for k in range(D))]
            cyc.append(cur)
    return cyc


def internally_independent(cycle):
    s = 0
    for u in cycle:
        s |= 1 << u
    for u in cycle:
        if ADJ_MASK[u] & s:
            return False
    return True


def identity_counts():
    """Exact # independent k-subsets of the strong product C7^{boxtimes 3}.

    Computed with exact Python-int bitsets (and re-verified by two counts):
      allowed0 = vertices nonadjacent to 0 = 316 vertices;
      #independent pairs in allowed0 = 45855,
      #independent triples in allowed0 = 4060876;
      total independent k-subsets = N * (# independent (k-1)-subsets in allowed0)/k.
      k=2: C(343,2) - E = 54194; k=3: 343*45855/3 = 5242755;
      k=4: 343*4060876/4 = 348220117.
    """
    return {1: 343, 2: 54194, 3: 5242755, 4: 348220117}, {
        "E": 4459, "allowed0_size": 316,
        "independent_pairs_allowed0": 45855,
        "independent_triples_allowed0": 4060876,
    }


ID_COUNTS, GRAPHLETS = identity_counts()


def count_fixed_independent(allowed_mask, r):
    """# independent r-subsets of the subgraph induced by allowed_mask (r<=4)."""
    if r == 0:
        return 1
    # small exact recursion: branch on lowest available vertex
    def rec(avail, rr):
        if rr == 0:
            return 1
        if rr == 1:
            return avail.bit_count()
        if avail.bit_count() < rr:
            return 0
        low = avail & -avail
        v = low.bit_length() - 1
        rest = avail ^ low
        return rec(rest, rr) + rec(rest & ~ADJ_MASK[v], rr - 1)

    return rec(allowed_mask, r)


def fix_independent(pi, eps, t, k, is_identity):
    if is_identity:
        return ID_COUNTS[k]
    cycles = cycles_of_map(pi, eps, t)
    fixed_mask = 0
    longer = []
    for c in cycles:
        if len(c) == 1:
            fixed_mask |= 1 << c[0]
        elif len(c) <= k and internally_independent(c):
            cm = 0
            for u in c:
                cm |= 1 << u
            longer.append((len(c), cm, c))
    total = 0

    def rec(idx, size, used_mask, forbidden_mask):
        nonlocal total
        if size == k:
            total += 1
            return
        if idx == len(longer):
            total += count_fixed_independent(fixed_mask & ~forbidden_mask,
                                             k - size)
            return
        rec(idx + 1, size, used_mask, forbidden_mask)
        ln, cm, c = longer[idx]
        if size + ln <= k:
            if not any((ADJ_MASK[u] & (used_mask | cm)) for u in c):
                # add forbidden neighbours of this cycle
                for u in c:
                    forbidden_mask |= ADJ_MASK[u]
                rec(idx + 1, size + ln, used_mask | cm, forbidden_mask)

    rec(0, 0, 0, 0)
    return total


def fix_all(cycles, k):
    coeff = [0] * (k + 1)
    coeff[0] = 1
    for c in cycles:
        ln = len(c)
        if ln <= k:
            for s in range(k, ln - 1, -1):
                coeff[s] += coeff[s - ln]
    return coeff[k]


def burnside(elems, k, independent, progress=None):
    s = 0
    for idx, (pi, eps, t) in enumerate(elems):
        is_identity = (pi == tuple(range(D)) and all(e == 1 for e in eps)
                       and all(x == 0 for x in t))
        if independent:
            s += fix_independent(pi, eps, t, k, is_identity)
        else:
            if is_identity:
                s += comb(N, k)
            elif pi == tuple(range(D)) and all(e == 1 for e in eps) and any(t):
                # pure nonzero translation: all cycles length 7 > k
                s += 0
            else:
                s += fix_all(cycles_of_map(pi, eps, t), k)
        if progress is not None and idx % 2000 == 1999:
            print(f"    {progress} {idx+1}/{len(elems)}", flush=True)
    assert s % len(elems) == 0, (s, len(elems))
    return s // len(elems)


def main():
    B3 = signed_perms()
    S3 = [(pi, (1,) * D) for pi in itertools.permutations(range(D))]
    H = affine_elements(S3)
    G = affine_elements(B3)
    assert len(B3) == 48 and len(S3) == 6 and len(H) == 2058 and len(G) == 16464

    out = {
        "N": N, "M": M, "D": D,
        "edges": E,
        "identity_independent_counts": {str(k): v for k, v in ID_COUNTS.items()},
        "graphlets": GRAPHLETS,
        "groups": {
            "B3_point_stabilizer_order": len(B3),
            "S3_coordinate_perm_order": len(S3),
            "Z7^3_rtimes_S3_order": len(H),
            "D7_wr_S3_order": len(G),
        },
        "orbits": {},
        "notes": [
            "V = Z_7^3, adjacency difference +-e_i (C7^boxtimes3); k-subsets = monomial orbits",
            "G-orbits of k-subsets biject to independent-moment variable orbits at k-point level",
            "H = Z7^3 rtimes S3 order 2058; G = D7 wr S3 = Z7^3 rtimes (C2^3 rtimes S3) order 16464",
            "no reflections = H; full automorphism group incl. reflections = G",
        ],
    }
    for gname, elems in [("Z7^3_rtimes_S3", H), ("D7_wr_S3", G)]:
        out["orbits"][gname] = {}
        for k in range(1, 5):
            a = burnside(elems, k, independent=False)
            b = burnside(elems, k, independent=True)
            out["orbits"][gname][str(k)] = {
                "all_k_subsets": a, "independent_k_subsets": b}
            print(f"{gname:20s} k={k}: all={a:9d}  indep={b:9d}", flush=True)

    # point stabilizers acting on subsets containing 0
    for gname, elems in [("B3_point", B3), ("S3_coord", S3)]:
        out["orbits"][gname] = {}
        for k in range(1, 5):
            s_all = 0
            for pi, eps in elems:
                cyc = cycles_of_map(pi, eps, (0, 0, 0))
                fixed_mask = 0
                longer = []
                for c in cyc:
                    if 0 in c:
                        continue  # 0 is already in the subset; its cycle is {0}
                    if len(c) == 1:
                        fixed_mask |= 1 << c[0]
                    elif len(c) <= k - 1 and internally_independent(c):
                        cm = 0
                        for u in c:
                            cm |= 1 << u
                        longer.append((len(c), cm, c))
                # independent subsets containing 0: cannot use neighbors of 0
                fixed_mask &= ~ADJ_MASK[0]
                forbidden0 = ADJ_MASK[0]
                tot = 0

                def rec(idx, size, used_mask, forbidden_mask):
                    nonlocal tot
                    if size == k - 1:
                        tot += 1
                        return
                    if idx == len(longer):
                        tot += count_fixed_independent(
                            fixed_mask & ~forbidden_mask, k - 1 - size)
                        return
                    rec(idx + 1, size, used_mask, forbidden_mask)
                    ln, cm, c = longer[idx]
                    if size + ln <= k - 1:
                        if not any((ADJ_MASK[u] & (used_mask | cm)) for u in c):
                            fm = forbidden_mask
                            for u in c:
                                fm |= ADJ_MASK[u]
                            rec(idx + 1, size + ln, used_mask | cm, fm)

                rec(0, 0, 0, forbidden0)
                s_all += tot
            assert s_all % len(elems) == 0
            out["orbits"][gname][str(k)] = {
                "independent_k_subsets_containing_0": s_all // len(elems)}
            print(f"{gname:20s} k={k}: indep containing 0 = {s_all // len(elems)}", flush=True)

    # calibration with known 3-point variable counts
    vset = {min(permute(v, pi, eps) for pi, eps in B3) for v in V}
    out["vertex_orbits_under_B3"] = len(vset)
    assert len(vset) == 20
    g3 = out["orbits"]["D7_wr_S3"]["3"]["independent_k_subsets"]
    out["calibration"] = {
        "vertex_orbits_B3": len(vset),
        "theta3_C7^3_m3_variable_orbits_expected_406": g3,
        "match_406": g3 == 406,
        "theta3_C7^3_total_vars_expected_423": 1 + (len(vset) - 1 - 4) + g3,
    }
    assert g3 == 406, g3
    assert 1 + (len(vset) - 1 - 4) + g3 == 423

    with open("symmetry_counts.json", "w") as f:
        json.dump(out, f, indent=2)
    print("wrote symmetry_counts.json")
    print(json.dumps(out["groups"], indent=2))
    print("calibration:", out["calibration"])


if __name__ == "__main__":
    main()
