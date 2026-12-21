"""Profile the d=6 M=1118 seed: fibers, 2D slices, tail patterns, coverage.

Read-only on seeds/. Writes profile_output.json next to this script.
Invocation:
  TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error profile_seed.py
"""
from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d6_M1118.txt"
D = 6
Q = 7


def load_points(path: Path) -> np.ndarray:
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        row = [int(t) for t in s.split()]
        assert len(row) == D, row
        pts.append(row)
    a = np.asarray(pts, dtype=np.int64)
    assert a.shape == (1118, D), a.shape
    assert a.min() >= 0 and a.max() < Q
    return a


def check_zero_conflict(pts: np.ndarray) -> tuple[bool, int]:
    """Direct exact pairwise check, blockwise."""
    M = len(pts)
    conflicts = 0
    for i in range(M):
        diff = np.abs(pts[i + 1 :] - pts[i][None, :])
        cd = np.minimum(diff, Q - diff)
        bad = np.all(cd <= 1, axis=1)
        conflicts += int(bad.sum())
    return conflicts == 0, conflicts


def coverage_tensor(pts: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    arr = np.zeros((Q,) * D, dtype=np.uint8)
    for p in pts:
        arr[tuple(int(x) for x in p)] = 1
    shapes = tuple(range(D))
    covered = np.zeros((Q,) * D, dtype=bool)
    mult = np.zeros((Q,) * D, dtype=np.int16)
    for shift in itertools.product((-1, 0, 1), repeat=D):
        rolled = np.roll(arr, shift, axis=shapes)
        covered |= rolled.astype(bool)
        mult += rolled
    return arr, covered, mult


def main() -> None:
    pts = load_points(SEED)
    ok, nconf = check_zero_conflict(pts)
    M = int(len(pts))
    arr, covered, mult = coverage_tensor(pts)
    uncovered = int((~covered).sum())
    in_set = arr.astype(bool)

    out: dict = {
        "seed": str(SEED),
        "d": D,
        "M": M,
        "zero_conflict": ok,
        "pairwise_conflicts": nconf,
        "distinct_points": int(len(np.unique(pts, axis=0))),
        "total_cells": Q**D,
        "uncovered_cells": uncovered,
        "maximal": uncovered == 0,
        "covered_cells": int(covered.sum()),
        "covered_fraction": float(covered.mean()),
        "conflict_multiplicity_histogram": {str(k): int(v) for k, v in zip(*np.unique(mult, return_counts=True))},
        "mean_conflict_multiplicity_on_covered": float(mult[covered].mean()),
    }

    # 1D fibers: fix coordinate j to value a.
    fib = {}
    for j in range(D):
        counts = arr.sum(axis=tuple(k for k in range(D) if k != j))
        # arr.sum collapses the other axes; remaining axis order is coordinate j
        counts = [int(x) for x in counts]
        fib[f"j{j}"] = {
            "counts": counts,
            "sum": sum(counts),
            "min": min(counts),
            "max": max(counts),
            "min_slices": [a for a in range(Q) if counts[a] == min(counts)],
            "max_slices": [a for a in range(Q) if counts[a] == max(counts)],
            "ratio_max_min": (max(counts) / min(counts)) if min(counts) > 0 else None,
        }
    out["one_d_fibers"] = fib

    # 2D slices for all coordinate pairs.
    sl = {}
    for j, k in itertools.combinations(range(D), 2):
        keep = [j, k]
        axes = tuple(x for x in range(D) if x not in keep)
        mat = arr.sum(axis=axes)
        # after summing, remaining axes are sorted keep order [j,k]
        mat = np.asarray(mat, dtype=np.int64)
        vals = mat.reshape(-1)
        sl[f"j{j}_k{k}"] = {
            "matrix": mat.tolist(),
            "flat_counts_sorted": sorted(int(v) for v in vals),
            "min": int(vals.min()),
            "max": int(vals.max()),
            "zeros": int((vals == 0).sum()),
            "mean": float(vals.mean()),
            "nonzero": int((vals > 0).sum()),
            "histogram": {str(int(v)): int(c) for v, c in zip(*np.unique(vals, return_counts=True))},
        }
    out["two_d_slices"] = sl

    # Tail structure: group points by last r coordinates (r=1,2,3) and by
    # complementary prefixes, collecting the multiset of tail patterns.
    def pattern_stats(prefix_axes: list[int], tail_axes: list[int]) -> dict:
        by_prefix: dict[tuple, list[tuple]] = defaultdict(list)
        for row in pts.tolist():
            by_prefix[tuple(row[a] for a in prefix_axes)].append(tuple(row[a] for a in tail_axes))
        patterns = Counter(tuple(sorted(v)) for v in by_prefix.values())
        pattern_list = []
        for pat, freq in sorted(patterns.items(), key=lambda kv: (-len(kv[0]), -kv[1], kv[0])):
            pattern_list.append({"tail_set": [list(x) for x in pat], "weight": len(pat), "num_prefixes": int(freq)})
        return {
            "prefix_axes": prefix_axes,
            "tail_axes": tail_axes,
            "distinct_prefixes": len(by_prefix),
            "num_distinct_pattern_types": len(patterns),
            "pattern_weight_histogram": {str(w): int(c) for w, c in Counter(len(p) for p in by_prefix.values()).items()},
            "patterns": pattern_list,
        }

    tails = {}
    # all ways to choose tail axes of size 1,2,3
    for r in (1, 2, 3):
        for tail in itertools.combinations(range(D), r):
            prefix = [x for x in range(D) if x not in tail]
            key = "prefix" + "".join(map(str, prefix)) + "_tail" + "".join(map(str, tail))
            tails[key] = pattern_stats(prefix, tail)
    out["tail_patterns"] = tails

    # Low-occupancy slices / fibers summary.
    all_fib_vals = [(j, a, fib[f"j{j}"]["counts"][a]) for j in range(D) for a in range(Q)]
    all_fib_vals.sort(key=lambda t: t[2])
    all_slice_vals = []
    for j, k in itertools.combinations(range(D), 2):
        mat = sl[f"j{j}_k{k}"]["matrix"]
        for a in range(Q):
            for b in range(Q):
                all_slice_vals.append((j, k, a, b, int(mat[a][b])))
    all_slice_vals.sort(key=lambda t: t[4])
    out["lowest_one_d_fibers"] = [{"coord": j, "value": a, "count": c} for j, a, c in all_fib_vals[:20]]
    out["lowest_two_d_slices"] = [
        {"coords": [j, k], "values": [a, b], "count": c} for j, k, a, b, c in all_slice_vals[:30]
    ]

    # symmetry check: cyclic translation stabilizers of the set, coordinate permutations
    pts_set = set(map(tuple, pts.tolist()))
    trans_stab = []
    for t in itertools.product(range(Q), repeat=D):
        if t == (0,) * D:
            continue
        # test only if quick: t must be in difference set; skip full scan for speed
        pass
    # Count difference vectors in {-1,0,1}^d to detect close pairs at Lee distance pattern
    # and test whether all 7 cyclic shifts in coordinate D-1 are stabilizers.
    stab_by_coord = {}
    for j in range(D):
        good = []
        for a in range(1, Q):
            shifted = pts.copy()
            shifted[:, j] = (shifted[:, j] + a) % Q
            if np.array_equal(np.sort(shifted, axis=0), np.sort(pts, axis=0)):
                good.append(a)
        stab_by_coord[str(j)] = good
    out["single_coord_cyclic_stabilizers"] = stab_by_coord

    # per-coordinate value histogram
    out["coordinate_value_counts"] = [[int(x) for x in arr.sum(axis=tuple(k for k in range(D) if k != j))] for j in range(D)]

    (HERE / "profile_output.json").write_text(json.dumps(out, indent=1) + "\n")
    # concise console summary
    print("d", D, "M", M, "zero_conflict", ok, "uncovered", uncovered, "maximal", uncovered == 0)
    print("covered_fraction", out["covered_fraction"], "mean_mult", out["mean_conflict_multiplicity_on_covered"])
    print("multiplicity histogram", out["conflict_multiplicity_histogram"])
    for j in range(D):
        f = fib[f"j{j}"]
        print(f"fiber j{j}: {f['counts']} min={f['min']} max={f['max']}")
    for pair, v in sl.items():
        print(f"slices {pair}: min={v['min']} max={v['max']} zeros={v['zeros']} sorted={v['flat_counts_sorted']}")
    print("lowest fibers:", out["lowest_one_d_fibers"][:10])
    print("lowest slices:", out["lowest_two_d_slices"][:10])
    print("tail patterns prefix0123_tail45: types", tails["prefix0123_tail45"]["num_distinct_pattern_types"],
          "weights", tails["prefix0123_tail45"]["pattern_weight_histogram"])
    for key, v in tails.items():
        if key in ("prefix01234_tail5", "prefix0123_tail45", "prefix45_tail0123", "prefix012_tail345", "prefix01234_tail5"):
            print("tail", key, "distinct_prefixes", v["distinct_prefixes"], "types", v["num_distinct_pattern_types"],
                  "weight_hist", v["pattern_weight_histogram"])
    print("cyclic stabilizers:", stab_by_coord)


if __name__ == "__main__":
    main()
