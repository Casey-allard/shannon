#!/usr/bin/env python3
"""Exact stabilizer / orbit structure of the d=6 M=1118 seed.

The isometry group of the strong-product torus Z_7^6 (C7^boxtimes 6) is
  (D7)^6 rtimes S6,   g(x)_i = s_i * x_{perm(i)} + t_i  (mod 7),
with s_i in {+1,-1}, perm in S6, t in Z_7^6.

Because |I|=1118 is not divisible by 7, the translation stabilizer of I is
trivial (a nonzero translation has orbits of size 7).  Hence for each signed
coordinate permutation (46080 of them) at most one translation t can map I to
itself, and it is determined by the coordinate sums:
  t_i = (sum_{x in I} x_i - sum_{y in sigma(I)} y_i) * |I|^{-1} mod 7.

We enumerate all signed permutations, find the full automorphism group G of I,
and compute the G-orbit decomposition of the Phi=1 point set (1337 points:
1118 seed + 219 tight non-seed) and of the tight non-seed points.

Writes output_symmetry_orbits.json.
"""
import itertools
import json
import os
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d6_M1118.txt"))
NPZ = os.path.join(HERE, "phi_d6_seed.npz")


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(x) for x in s.split()))
    return pts


def main():
    t0 = time.time()
    pts = load_seed(SEED)
    M = len(pts)
    coords = np.array(pts, dtype=np.int64)
    seed_flat = (coords @ POW7).astype(np.int64)
    seed_sorted = np.sort(seed_flat)
    invM = pow(M % 7, -1, 7)
    sumI = coords.sum(axis=0) % 7
    all_flat = np.arange(N, dtype=np.int64)
    grid = np.moveaxis(np.indices((7,) * D, dtype=np.int8), 0, -1).reshape(N, D).astype(np.int64)

    automorphisms = []
    perms = list(itertools.permutations(range(D)))
    signs_all = [np.array(s, dtype=np.int64) for s in itertools.product((1, 6), repeat=D)]
    print("enumerating %d signed perms x %d perms = %d ..." % (len(signs_all), len(perms), len(signs_all) * len(perms)))
    for perm in perms:
        base = coords[:, list(perm)]
        for sgn in signs_all:
            y = (base * sgn[None, :]) % 7
            t = (sumI - y.sum(axis=0)) % 7
            t = (t * invM) % 7
            mapped = ((y + t[None, :]) % 7) @ POW7
            mapped.sort()
            if np.array_equal(mapped, seed_sorted):
                automorphisms.append((tuple(int(p) for p in perm),
                                      tuple(int(x) for x in sgn),
                                      tuple(int(x) for x in t)))
    order = len(automorphisms)
    print("automorphism group order =", order, "elapsed %.1fs" % (time.time() - t0))
    for g in automorphisms[:20]:
        print("  ", g)

    # action helper on flat points
    def apply_g(g, flats):
        perm, sgn, t = g
        c = grid[flats]
        y = (c[:, list(perm)] * np.array(sgn, dtype=np.int64)[None, :] + np.array(t, dtype=np.int64)[None, :]) % 7
        return (y @ POW7).astype(np.int64)

    # orbits on a flat-index set
    def orbits(flats):
        flats = [int(x) for x in flats]
        idx = {x: i for i, x in enumerate(flats)}
        parent = list(range(len(flats)))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra

        for g in automorphisms:
            mapped = apply_g(g, np.array(flats, dtype=np.int64)).tolist()
            for a, b in zip(flats, mapped):
                union(idx[a], idx[b])
        groups = {}
        for i, x in enumerate(flats):
            groups.setdefault(find(i), []).append(x)
        return list(groups.values())

    data = np.load(NPZ)
    phi = data["phi"].astype(np.int64)
    phi1 = np.flatnonzero(phi == 1)
    tight_nonseed = np.array([int(x) for x in phi1 if int(x) not in set(int(v) for v in seed_flat)], dtype=np.int64)
    print("Phi=1 points:", len(phi1), "tight nonseed:", len(tight_nonseed))

    orb_phi1 = orbits(phi1)
    orb_tight = orbits(tight_nonseed)
    hist_phi1 = Counter(len(o) for o in orb_phi1)
    hist_tight = Counter(len(o) for o in orb_tight)
    print("Phi=1 orbit count:", len(orb_phi1), "size histogram:", dict(sorted(hist_phi1.items())))
    print("tight nonseed orbit count:", len(orb_tight), "size histogram:", dict(sorted(hist_tight.items())))

    out = {
        "M": M,
        "isometry_group_order_total": 14 ** D * 720,
        "translation_stabilizer_trivial_reason": "|I|=1118 not divisible by 7",
        "automorphism_group_order": order,
        "automorphisms": [
            {"perm": list(g[0]), "signs": [1 if s == 1 else -1 for s in g[1]], "translation": list(g[2])}
            for g in automorphisms
        ],
        "phi1_point_count": int(len(phi1)),
        "phi1_orbit_count": len(orb_phi1),
        "phi1_orbit_size_histogram": {str(k): int(v) for k, v in sorted(hist_phi1.items())},
        "tight_nonseed_count": int(len(tight_nonseed)),
        "tight_nonseed_orbit_count": len(orb_tight),
        "tight_nonseed_orbit_size_histogram": {str(k): int(v) for k, v in sorted(hist_tight.items())},
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(HERE, "output_symmetry_orbits.json"), "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("wrote output_symmetry_orbits.json elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
