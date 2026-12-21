"""Profile the d=7 M=3686 seed: 1D lines, 2D coordinate fibers, 2D-indexed 5D
slices, free-vertex conflict counts, and exact single-line release test.

Run:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  profile_seed.py
"""
import json
import os
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

import common as C

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.join(
    HERE, "..", "..", "..", "..", "..",
    "seeds", "d7_M3686.txt",
)
SEED = os.path.normpath(SEED)


def conflict_counts_np(pts):
    """counts[v] = number of points of I in the closed conflict nbhd of v."""
    P = np.asarray(pts, dtype=np.int64)
    counts = np.zeros(C.NVERT, dtype=np.int32)
    w = np.asarray(C.POW7[:7], dtype=np.int64)
    for o in C.OFFSETS:
        oa = np.asarray(o, dtype=np.int64)
        Q = (P + oa) % 7
        idx = Q @ w
        np.add.at(counts, idx, 1)
    return counts


def line_hist(pts, axis):
    cnt = Counter()
    for p in pts:
        key = p[:axis] + p[axis + 1:]
        cnt[key] += 1
    hist = Counter(cnt.values())
    total = 7 ** 6
    h = {k: int(hist.get(k, 0)) for k in range(0, 4)}
    h["empty"] = int(total - sum(hist.values()))
    return h


def fiber2_hist(pts, a, b):
    cnt = Counter()
    for p in pts:
        key = p[:a] + p[a + 1:b] + p[b + 1:]
        cnt[key] += 1
    hist = Counter(cnt.values())
    total = 7 ** 5
    return {k: int(hist.get(k, 0)) for k in range(0, 11)}, total


def slices_fix2(pts, a, b):
    """Fix coordinates a,b -> slices over the remaining 5 coordinates."""
    cnt = Counter()
    for p in pts:
        cnt[(p[a], p[b])] += 1
    sizes = [int(cnt.get((i, j), 0)) for i in range(7) for j in range(7)]
    return sizes


def exact_line_repack(pts_set, boundary_counts, line_indices, axis):
    """Exact max independent set on the 7-vertex line given boundary.

    line_indices[k] = flat index of vertex with coordinate `axis` == k and the
    other six coordinates fixed to the line key.  allowed[k] iff the vertex has
    no conflict with boundary (counts of I-points in its arbitrary nbhd - its
    own contribution if occupied).
    """
    allowed = []
    for k in range(7):
        v = line_indices[k]
        c = int(boundary_counts[v])
        if tuple(v) in pts_set:  # placeholder; caller passes occupancy
            pass
        allowed.append(c)
    return allowed


def main():
    t0 = time.time()
    out = {}
    pts = C.load_points(SEED)
    M = len(pts)
    assert M == 3686, M
    out["seed_path"] = os.path.relpath(SEED, HERE)
    out["seed_sha256"] = C.sha256_file(SEED)
    out["canonical_sha256"] = C.sha256_points(pts)
    out["M"] = M
    out["distinct"] = len(set(pts)) == M
    v = C.verify_both(pts)
    out["verify_bitmask_numpy"] = v

    # Free-vertex conflict counts
    counts = conflict_counts_np(pts)
    out["total_vertices"] = C.NVERT
    occupied_mask = np.zeros(C.NVERT, dtype=bool)
    occ_idx = np.asarray([C.point_index(p) for p in pts], dtype=np.int64)
    occupied_mask[occ_idx] = True
    counts_free = counts[~occupied_mask]
    out["free_vertex_count"] = int(counts_free.size)
    ch = Counter(int(x) for x in counts_free)
    out["free_conflict_hist"] = {str(k): int(ch.get(k, 0)) for k in sorted(ch)}
    out["free_conflict_min"] = int(counts_free.min())
    out["free_conflict_mean"] = float(counts_free.mean())
    out["free_vertices_with_0_conflicts"] = int(np.sum(counts_free == 0))
    out["free_vertices_with_1_conflict"] = int(np.sum(counts_free == 1))
    out["free_vertices_with_2_conflicts"] = int(np.sum(counts_free == 2))
    # occupied self count check
    out["occupied_counts_min"] = int(counts[occupied_mask].min())
    out["occupied_counts_max"] = int(counts[occupied_mask].max())

    # 1D line occupancy histograms per axis
    out["line_occupancy"] = {}
    for ax in range(7):
        out["line_occupancy"][str(ax)] = line_hist(pts, ax)

    # 2D coordinate-fiber occupancy histograms per coordinate pair
    out["fiber2_occupancy"] = {}
    for a, b in combinations(range(7), 2):
        h, total = fiber2_hist(pts, a, b)
        out["fiber2_occupancy"]["%d%d" % (a, b)] = h

    # 2D-indexed 5D slices: fix pair (a,b), 49 slices
    out["slices_fix2"] = {}
    for a, b in combinations(range(7), 2):
        sizes = slices_fix2(pts, a, b)
        nz = [s for s in sizes if s > 0]
        out["slices_fix2"]["%d%d" % (a, b)] = {
            "nonzero_slices": len(nz),
            "max": max(sizes),
            "min_positive": min(nz) if nz else 0,
            "sizes_sorted": sorted(sizes, reverse=True),
        }

    # Exact single-line release test: for every axis and every line, the exact
    # maximum independent set of the 7-vertex C7 induced by candidate vertices
    # (vertices with boundary-conflict count == 0) vs current occupancy.
    out["single_line_release"] = {}
    # precompute independent subsets of C7 (as 7-bit masks) and their sizes
    indep_masks = []
    for m in range(128):
        ok = True
        for i in range(7):
            if (m >> i) & 1 and (m >> ((i + 1) % 7)) & 1:
                ok = False
                break
        if ok:
            indep_masks.append(m)
    indep_masks.sort(key=lambda m: -bin(m).count("1"))
    out["c7_independent_masks"] = len(indep_masks)

    gains = []
    for ax in range(7):
        # group occupied points by line key
        occ_by_line = defaultdict(set)
        for p in pts:
            key = p[:ax] + p[ax + 1:]
            occ_by_line[key].add(p[ax])
        # candidate lines: those with >=1 occupied point and occupancy < 3
        n_checked = 0
        n_gain = 0
        gain_examples = []
        for key, occ_axes in occ_by_line.items():
            cur = len(occ_axes)
            n_checked += 1
            # allowed axes: vertex not conflicting with I outside this line.
            # counts[v] includes I-points in the line too; remove those.
            allowed_mask = 0
            for k in range(7):
                p = list(key[:ax]) + [k] + list(key[ax:])
                p = tuple(p)
                c = int(counts[C.point_index(p)])
                # subtract conflicts from points inside this line
                in_line_conf = 0
                for j in occ_axes:
                    if min((k - j) % 7, (j - k) % 7) <= 1:
                        in_line_conf += 1
                if c - in_line_conf == 0:
                    allowed_mask |= (1 << k)
            best = 0
            for m in indep_masks:
                if (m & ~allowed_mask) == 0:
                    best = bin(m).count("1")
                    break
            if best > cur:
                n_gain += 1
                gains.append((ax, key, cur, best, allowed_mask))
                if len(gain_examples) < 10:
                    gain_examples.append(
                        {"axis": ax, "line_key": list(key), "current": cur,
                         "exact_max": best, "allowed_mask": allowed_mask,
                         "occ_axes": sorted(occ_axes)}
                    )
        out["single_line_release"][str(ax)] = {
            "lines_with_points": n_checked,
            "lines_improvable": n_gain,
            "examples": gain_examples,
        }
    out["single_line_total_improvable"] = len(gains)

    # Exact single 2D-fiber release test is done in release2d.py (heavier).
    out["elapsed_s"] = round(time.time() - t0, 2)

    with open(os.path.join(HERE, "profile_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
