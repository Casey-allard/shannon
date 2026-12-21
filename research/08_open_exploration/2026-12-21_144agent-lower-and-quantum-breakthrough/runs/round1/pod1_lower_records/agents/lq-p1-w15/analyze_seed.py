#!/usr/bin/env python3
"""Exact structural analysis of the d=7 M=3686 seed in Z_7^7.

Reads only the campaign seed file (read-only), writes only into this
agent's own directory.  Two independent 0-conflict checks are included.
"""
import json
import os
from collections import Counter
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "..", "seeds", "d7_M3686.txt"))


def load_points(path):
    pts = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(t) for t in s.split()]
            if len(row) != 7 or any(x < 0 or x > 6 for x in row):
                raise ValueError("bad row: " + s)
            pts.append(tuple(row))
    return pts


def check_bitmask(pts, d=7):
    """Method 1: exact packed bitmask over the whole cube Z_7^d.

    Bit idx corresponds to the base-7 index of a vertex; the bit array is
    stored as a bytearray (8 bits per byte).  For each point we query all
    3^d positions of p + S^d against the occupied-point bitmask before
    marking p itself.  A set bit means a previously inserted point lies in
    p + S^d, i.e. a conflict (forbidden difference in {-1,0,1}^d).
    """
    offsets = np.array(list(np.ndindex(*([3] * d))), dtype=np.int16) - 1
    powers = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
    n = 7 ** d
    bits = bytearray((n + 7) // 8)
    for p in pts:
        pa = np.array(p, dtype=np.int16)
        idx = (((pa[None, :] + offsets) % 7) * powers[None, :]).sum(axis=1)
        for v in idx.tolist():
            byte_i, bit_i = divmod(v, 8)
            if bits[byte_i] & (1 << bit_i):
                return False, "conflict at point %r" % (p,)
        pidx = int((pa.astype(np.int64) * powers).sum())
        bits[pidx // 8] |= 1 << (pidx % 8)
    if sum(b.bit_count() for b in bits) != len(pts):
        return False, "duplicate points in bitmask"
    return True, "ok"


def check_direct(pts, d=7):
    """Method 2: pairwise direct cyclic-coordinate/Chebyshev test."""
    # Difference histogram over all pairs via numpy (verifies no forbidden diff)
    arr = np.array(pts, dtype=np.int16)
    N = len(pts)
    # For a full exact pair enumeration on 3686 points: 6.8M pairs, feasible
    # but do it in chunks to bound memory.
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        # remove self-pairs
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            return False, "direct conflict in chunk %d" % start
    return True, "ok"


def main():
    pts = load_points(SEED)
    M = len(pts)
    out = {"seed_path": SEED, "M": M}
    assert len(set(pts)) == M, "duplicate points"

    ok1, m1 = check_bitmask(pts)
    ok2, m2 = check_direct(pts)
    out["check_bitmask"] = {"ok": ok1, "msg": m1}
    out["check_direct"] = {"ok": ok2, "msg": m2}
    assert ok1 and ok2, (m1, m2)

    arr = np.array(pts, dtype=np.int16)

    # 1D fiber occupancy for each coordinate
    one_d = {}
    for c in range(7):
        cnt = Counter(int(v) for v in arr[:, c])
        one_d[str(c)] = [cnt.get(t, 0) for t in range(7)]
    out["one_d_slice_counts"] = one_d

    # 2D occupancy for coordinate pairs (coordinate order as given)
    two_d = {}
    for a, b in combinations(range(7), 2):
        cnt = {}
        for x, y in zip(arr[:, a], arr[:, b]):
            cnt[(int(x), int(y))] = cnt.get((int(x), int(y)), 0) + 1
        two_d["%d,%d" % (a, b)] = {
            "min": min(cnt.values()) if cnt else 0,
            "max": max(cnt.values()) if cnt else 0,
            "nonzero": len(cnt),
            "sum": sum(cnt.values()),
        }
    out["two_d_slice_stats"] = two_d

    # Difference distribution: counts of differences (mod 7) in each
    # "type": how many coordinates are in {0,±1} vs outside.
    # Conflict iff all 7 coordinates in {0,±1} for some pair.
    # Compute the number of nonzero difference vectors in S^7\{0} absent.
    # Instead compute for each pair the number of "far" coordinates (cyclic dist>=2).
    # Sample via exact counting of all pairs (6.79M) in chunks.
    far_hist = np.zeros(8, dtype=np.int64)
    hamming_hist = np.zeros(8, dtype=np.int64)  # number of nonzero coords
    diff_vec_counts = Counter()
    for i in range(M):
        diff = np.abs(arr[i:i + 1] - arr[i + 1:])
        diff = np.minimum(diff, 7 - diff)
        if diff.size == 0:
            continue
        far = (diff >= 2).sum(axis=1)
        for k, c in zip(*np.unique(far, return_counts=True)):
            far_hist[int(k)] += int(c)
        hz = (diff != 0).sum(axis=1)
        for k, c in zip(*np.unique(hz, return_counts=True)):
            hamming_hist[int(k)] += int(c)
    out["pair_far_coordinate_histogram"] = far_hist.tolist()
    out["pair_nonzero_coordinate_histogram"] = hamming_hist.tolist()
    out["num_pairs"] = M * (M - 1) // 2

    # Neighbor-in-cube conflicts? distribution of "near" pairs: far==0 would be conflict.
    # Record minimum far count among distinct pairs
    out["min_far_coordinates_between_distinct_pairs"] = int(np.nonzero(far_hist)[0].min())

    # Translation symmetry: does I + t = I for nonzero t?
    ptset = set(pts)
    transl_syms = []
    for t in range(7 ** 7):
        pass  # too large; only test candidate translations from a chosen anchor
    # Any translation symmetry maps anchor p0 to some point of I: t = q - p0.
    p0 = pts[0]
    for q in pts:
        t = tuple((q[i] - p0[i]) % 7 for i in range(7))
        if t == (0,) * 7:
            continue
        if all(tuple((p[i] + t[i]) % 7 for i in range(7)) in ptset for p in pts):
            transl_syms.append(t)
    out["translation_symmetries"] = transl_syms

    # Coordinate permutation symmetries: test all 5040 permutations by
    # mapping p0 to q and checking candidate coordinate perm.
    # For efficiency, use anchor difference-signature invariants.
    all_set = ptset
    # Count coordinate-permutation + translation symmetries of form x -> P x + b.
    sym_count = 0
    sym_examples = []
    perm_syms = []
    import itertools
    for perm in itertools.permutations(range(7)):
        # try translations b = q - P p0 for q in I, but use a fingerprint:
        # number of points with each coordinate value distribution must match.
        # Fast necessary check: sorted 1D histograms permuted.
        hists = [tuple(one_d[str(c)]) for c in range(7)]
        if any(hists[c] != hists[perm[c]] for c in range(7)):
            continue
        # check if some translation maps I to I. candidate b determined by image of p0
        found = False
        for q in pts:
            b = tuple((q[i] - p0[perm[i]]) % 7 for i in range(7))
            if all(tuple((p[perm[i]] + b[i]) % 7 for i in range(7)) in all_set for p in pts):
                found = True
                perm_syms.append({"perm": list(perm), "b": list(b)})
                break
        if found:
            sym_count += 1
    out["affine_monomial_symmetries"] = perm_syms
    out["affine_monomial_symmetry_count"] = sym_count

    # Rank of the point set over Q
    A = arr.astype(np.float64)
    out["rank_over_Q"] = int(np.linalg.matrix_rank(A))
    # F7 rank of differences from p0
    def f7_rank(rows):
        rows = [list(r) for r in rows]
        r = 0
        for c in range(7):
            piv = None
            for i in range(r, len(rows)):
                if rows[i][c] % 7 != 0:
                    piv = i
                    break
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = pow(rows[r][c] % 7, -1, 7)
            rows[r] = [(v * inv) % 7 for v in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c] % 7 != 0:
                    f = rows[i][c] % 7
                    rows[i] = [(rows[i][j] - f * rows[r][j]) % 7 for j in range(7)]
            r += 1
            if r == len(rows):
                break
        return r
    diffs = [[(p[i] - p0[i]) % 7 for i in range(7)] for p in pts]
    out["affine_rank_over_F7"] = f7_rank(diffs)

    # histograms of slice counts with named coordinates
    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "seed_analysis.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
