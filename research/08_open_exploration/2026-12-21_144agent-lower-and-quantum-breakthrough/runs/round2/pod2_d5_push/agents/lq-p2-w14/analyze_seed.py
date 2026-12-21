#!/usr/bin/env python3
"""Structural analysis of the d=5 M=367 seed (round 2, lq-p2-w14).

Computes:
  * exact 0-conflict verification of the seed (via tools/pod2_exact.py)
  * 1D slice profiles for all 5 coordinates; 2D profile summaries
  * difference-vector counts c(d) = #{x : x+d in S}; orbit-type distribution of
    differences (signed-permutation orbits of Z7^5)
  * translation stabilizer {t : S+t=S} via c(t)=367 (exact)
  * signed-permutation part of set stabilizer: A with c(A d)=c(d) for all d
  * affine-span rank of S; proof that full stabilizer in D14^5 : S5 is trivial
  * point orbit types under B5 = {+-1}^5 : S5 (fixing the origin)
"""
from __future__ import annotations

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]  # .../2026-12-21_...-breakthrough
sys.path.insert(0, str(HERE.parent.parent / "tools"))
from pod2_exact import verify_discrete, check_bound  # noqa: E402

SEED = CAMPAIGN / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D


def load():
    pts = []
    for line in SEED.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(t) for t in s.split()))
    return pts


def type_key(v):
    """Orbit type under signed permutations: sorted abs values in {0,1,2,3}."""
    return tuple(sorted(min(x, 7 - x) for x in v))


def main():
    pts = load()
    S = set(pts)
    M = len(pts)
    out = {"seed": str(SEED), "M": M, "d": D}

    v = verify_discrete(pts, D)
    out["verify_discrete"] = v
    out["bound"] = check_bound(M, D)

    # ---- 1D slice profiles ----
    profiles = {}
    for i in range(D):
        cnt = [0] * 7
        for p in pts:
            cnt[p[i]] += 1
        profiles[f"coord{i}"] = cnt
    out["slice_1d"] = profiles

    # ---- 2D profiles ----
    p2 = {}
    for i, j in itertools.combinations(range(D), 2):
        cnt = np.zeros((7, 7), dtype=int)
        for p in pts:
            cnt[p[i], p[j]] += 1
        p2[f"{i},{j}"] = {"min": int(cnt.min()), "max": int(cnt.max()),
                          "mean": float(cnt.mean()), "flattened": cnt.reshape(-1).tolist()}
    out["slice_2d_summary"] = {k: {"min": v["min"], "max": v["max"], "mean": round(v["mean"], 3)}
                               for k, v in p2.items()}

    # ---- difference counts ----
    # encode vector -> index base 7
    def enc(v):
        r = 0
        for x in v:
            r = r * 7 + x
        return r

    c = np.zeros(N, dtype=np.int32)
    arr = np.array(pts, dtype=np.int64)
    # differences mod 7: (M,M,D)
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    pow7 = (7 ** np.arange(D - 1, -1, -1)).astype(np.int64)
    idx = diff.reshape(-1, D) @ pow7
    c = np.bincount(idx, minlength=N).astype(np.int64)
    assert c.sum() == M * M
    out["diff_count_nonzero_entries"] = int((c > 0).sum())
    out["c0"] = int(c[0])

    # orbit types of difference vectors (4^? sorted abs): use counters
    dif_orbits = Counter()
    nz = np.nonzero(c)[0]
    for ix in nz:
        # decode
        x = int(ix)
        vv = []
        for k in range(D):
            vv.append(x % 7)
            x //= 7
        dif_orbits[type_key(vv)] += int(c[ix])
    out["difference_orbit_types"] = {"|".join(map(str, k)): int(v2) for k, v2 in sorted(dif_orbits.items())}
    out["conflict_difference_mass"] = {
        "B_minus_0": int(sum(c[enc(b)] for b in itertools.product([0, 1, 6], repeat=D) if any(b))),
        "definition": "sum over nonzero b in {0,1,6}^5 of c(b); must be 0 for an independent set",
    }

    # ---- translation stabilizer ----
    ts = []
    for t in itertools.product(range(7), repeat=D):
        if t == (0,) * D:
            continue
        if c[enc(t)] == M:
            ts.append(t)
    out["translation_stabilizer_nontrivial"] = ts
    out["translation_stabilizer_trivial"] = (len(ts) == 0)

    # ---- affine span rank ----
    base = np.array(pts[0], dtype=np.int64)
    diffs = (arr - base) % 7
    # rank over F7 by Gaussian elimination
    A = diffs.astype(np.int64).copy()
    rank = 0
    rows = A.tolist()
    ncol = D
    piv = 0
    for col in range(ncol):
        sel = None
        for r in range(piv, len(rows)):
            if rows[r][col] % 7:
                sel = r
                break
        if sel is None:
            continue
        rows[piv], rows[sel] = rows[sel], rows[piv]
        inv = pow(rows[piv][col] % 7, -1, 7)
        rows[piv] = [(x * inv) % 7 for x in rows[piv]]
        for r in range(len(rows)):
            if r != piv and rows[r][col] % 7:
                f = rows[r][col] % 7
                rows[r] = [(rows[r][k] - f * rows[piv][k]) % 7 for k in range(ncol)]
        piv += 1
        rank += 1
        if piv == len(rows):
            break
    out["affine_span_rank_F7"] = int(rank)

    # ---- signed permutation candidates preserving difference counts ----
    # build permutation of vector indices for each signed permutation of coordinates
    # vector index encoding: base7 big-endian
    allv = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int64)  # (N,D)
    # weight by powers such that enc
    p7 = (7 ** np.arange(D - 1, -1, -1)).astype(np.int64)
    cand_A = []
    for perm in itertools.permutations(range(D)):
        for signs in itertools.product([1, 6], repeat=D):  # multiply by +-1 mod 7
            # A(x)_k = signs[k] * x[perm[k]] mod 7
            mapped = (allv[:, perm] * np.array(signs)[None, :]) % 7
            midx = mapped @ p7
            if np.array_equal(c[midx], c):
                cand_A.append({"perm": list(perm), "signs": [1 if s == 1 else -1 for s in signs]})
    out["difference_count_preserving_A_count"] = len(cand_A)
    out["difference_count_preserving_A"] = cand_A
    # For each such A (if any), test whether it maps S to a translate of S.
    affine_stab = []
    for item in cand_A:
        perm = item["perm"]
        signs = [1 if s == 1 else 6 for s in item["signs"]]
        Apts = [(tuple((signs[k] * p[perm[k]]) % 7 for k in range(D))) for p in pts]
        Aset = set(Apts)
        # candidate translations: t = s - A(s0) for s in S, s0 = pts[0]
        found = None
        for s in pts:
            t = tuple((s[k] - Apts[0][k]) % 7 for k in range(D))
            if all(tuple((x[k] + t[k]) % 7 for k in range(D)) in S for x in Aset):
                found = t
                break
        if found is not None:
            affine_stab.append({"perm": item["perm"], "signs": item["signs"], "t": list(found)})
    out["affine_stabilizer_in_D14^5:S5"] = affine_stab
    out["full_automorphism_group_of_set_order"] = len(affine_stab)

    # ---- point orbit types under B5 = signed perms fixing origin ----
    orb = Counter(type_key(p) for p in pts)
    out["B5_point_orbit_types_occupied"] = {"|".join(map(str, k)): int(v2) for k, v2 in sorted(orb.items())}
    out["B5_number_of_orbits_occupied"] = len(orb)
    out["B5_number_of_possible_orbits"] = None  # 70; multiset of 5 from {0,1,2,3}

    # ---- canonical profile per point: translate point to origin, count B5 orbit types ----
    profiles_by_point = {}
    for p in pts:
        dd = [(x[k] - p[k]) % 7 for x in pts for k in [0]]
    # compute per-point orbit-type multiset (excluding origin)
    ptypes = []
    for p in pts:
        cnt = Counter()
        for x in pts:
            if x == p:
                continue
            v2 = tuple((x[k] - p[k]) % 7 for k in range(D))
            cnt[type_key(v2)] += 1
        key = tuple(sorted(cnt.items()))
        ptypes.append(key)
    out["translated_canonical_profile_distinct_count"] = len(set(ptypes))
    out["translated_canonical_profile_group_sizes"] = sorted(Counter(ptypes).values(), reverse=True)[:20]

    print(json.dumps(out, indent=1)[:12000])
    with open(HERE / "seed_analysis.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
