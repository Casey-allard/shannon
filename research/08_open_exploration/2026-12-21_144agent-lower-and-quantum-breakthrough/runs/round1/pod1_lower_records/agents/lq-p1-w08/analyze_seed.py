"""Analyze the d=6 seed code (read-only input) and benchmark numpy primitives.

Every Python run uses the locked interpreter/environment. No writes outside the
agent directory; no bytecode (python -B).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"


def load_seed(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(x) for x in s.split()]
            pts.append(row)
    return pts


def main():
    pts = load_seed(SEED)
    d = 6
    N = 7 ** d
    M = len(pts)
    print(f"seed points={M} d={d} N={N}")
    assert all(len(p) == d and all(0 <= x < 7 for x in p) for p in pts)
    flat = [sum(p[j] * 7 ** j for j in range(d)) for p in pts]
    assert len(set(flat)) == M, "duplicate points"
    # canonical sorted for hashing
    pts_sorted = sorted([tuple(p) for p in pts])
    print("first 3:", pts_sorted[:3])
    print("last 3:", pts_sorted[-3:])

    # ---- verification method 1: direct cyclic-coordinate pair check ----
    t0 = time.time()
    arr = np.array(pts_sorted, dtype=np.int16)
    # pairwise cyclic distance max over coords >= 2 for all pairs; do chunked.
    minmax = 99
    bad = 0
    all_idx = np.arange(M)
    for i0 in range(0, M, 128):
        rows = np.arange(i0, min(i0 + 128, M))
        A = arr[rows, None, :]
        diff = np.abs(A - arr[None, :, :])
        cyc = np.minimum(diff, 7 - diff)
        mm = cyc.max(axis=2)
        # strict upper triangle j > i
        mask = all_idx[None, :] > rows[:, None]
        bad += int(np.sum((mm < 2) & mask))
        minmax = min(minmax, int(mm[mask].min())) if mask.any() else minmax
    print(f"method1 cyclic-coordinate: conflicts={bad} min_maxdist={minmax} time={time.time()-t0:.2f}s")

    # ---- verification method 2: big-integer bitmask ----
    t0 = time.time()
    occ_bits = 0
    for v in flat:
        occ_bits |= (1 << v)
    # build conflict kernel bitmask over offsets {-1,0,1}^6 \ {0}
    import itertools
    offsets = []
    for o in itertools.product((-1, 0, 1), repeat=d):
        if all(x == 0 for x in o):
            continue
        enc = 0
        for j, oj in enumerate(o):
            enc += (oj % 7) * (7 ** j)
        offsets.append(enc)
    # conflict mask of origin point = bits at offset enc
    base = 0
    for enc in offsets:
        base |= (1 << enc)
    # translate base mask by each point v (coordinatewise mod 7) and test overlap
    # translate: decode point digits, shift each coordinate
    total_conf = 0
    # build mask(p) by mapping each offset
    offs = np.array([list(o) for o in itertools.product((-1, 0, 1), repeat=d)
                     if any(x != 0 for x in o)], dtype=np.int16)
    for p in pts_sorted:
        nd = (offs + np.array(p, dtype=np.int16)) % 7
        idx = nd @ (7 ** np.arange(d, dtype=np.int64))
        m = 0
        for v in idx.tolist():
            m |= (1 << v)
        inter = occ_bits & m
        total_conf += inter.bit_count()
    print(f"method2 bigint bitmask: ordered conflicts={total_conf} (pairs={total_conf//2}) time={time.time()-t0:.2f}s")

    # ---- bitmask translation speed: translate base bitset by a vector ----
    t0 = time.time()
    for rep in range(20):
        v = pts_sorted[rep % M]
        nd = (offs + np.array(v, dtype=np.int16)) % 7
        idx = nd @ (7 ** np.arange(d, dtype=np.int64))
        # build via sum of powers? loop over 728
        m = 0
        for u in idx.tolist():
            m |= (1 << u)
    print(f"bitmask build (728 bits set) per point: {(time.time()-t0)/20*1e3:.2f} ms")

    # ---- occupancy field F (box sum including self) ----
    occ = np.zeros(N, dtype=np.int16)
    occ[flat] = 1
    occ6 = occ.reshape((7,) * d)
    t0 = time.time()
    # separable box sum
    F = occ6.astype(np.int16)
    for ax in range(d):
        F = np.roll(F, 1, axis=ax) + F + np.roll(F, -1, axis=ax)
    print(f"convolution time: {(time.time()-t0)*1e3:.2f} ms, max F={F.max()}, mean F={F.mean():.3f}")
    Fflat = F.reshape(-1)
    print("F at occupied points: min", Fflat[flat].min(), "max", Fflat[flat].max(),
          "mean", Fflat[flat].mean())
    free = np.ones(N, dtype=bool)
    free[flat] = False
    fv = Fflat[free]
    vals, cnts = np.unique(fv, return_counts=True)
    print("F distribution over free sites:", dict(zip(vals.tolist(), cnts.tolist())))
    print("min F over free sites:", int(fv.min()), "count at min:", int(np.sum(fv == fv.min())))

    # slice distributions per coordinate
    A = arr
    print("slice counts per coordinate (7 values):")
    for j in range(d):
        c = np.bincount(A[:, j], minlength=7)
        print(f"  coord{j}: {c.tolist()}  min={c.min()} max={c.max()}")

    # benchmark box updates on F using flat neighbor gather
    # precompute neighbor offsets as flat index shifts? build for a point via digits
    pow7 = 7 ** np.arange(d, dtype=np.int64)
    wrap = np.array([[(x + o) % 7 for o in (-1, 0, 1)] for x in range(7)], dtype=np.int64)  # (7,3)
    rng = np.random.default_rng(0)
    sample = arr[rng.integers(0, M, size=2000)]
    t0 = time.time()
    for p in sample:
        ix = np.ix_(wrap[p[0]], wrap[p[1]], wrap[p[2]], wrap[p[3]], wrap[p[4]], wrap[p[5]])
        F[ix] -= 1
        F[ix] += 1
    dt = time.time() - t0
    print(f"np.ix_ box update x2: {dt/2000*1e6:.1f} us per double update")
    # flat neighbor array for one point
    nbr_cache = {}
    t0 = time.time()
    for p in sample[:500]:
        key = tuple(p.tolist())
        nd = (offs + np.array(p, dtype=np.int16)) % 7
        idx = nd @ pow7
        Fflat[idx] -= 1
        Fflat[idx] += 1
    print(f"flat fancy box update x2: {(time.time()-t0)/500*1e6:.1f} us per double update")

    out = {
        "seed": str(SEED),
        "M": M,
        "d": d,
        "N": N,
        "pairwise_conflicts_method1_direct_cyclic": int(bad),
        "pairwise_conflicts_method2_bigint": int(total_conf // 2),
        "min_cyclic_max_distance": int(minmax),
        "F_at_occupied_min_max_mean": [int(Fflat[flat].min()), int(Fflat[flat].max()), float(Fflat[flat].mean())],
        "F_free_distribution": {str(k): int(v) for k, v in zip(vals.tolist(), cnts.tolist())},
        "slice_counts": [np.bincount(A[:, j], minlength=7).tolist() for j in range(d)],
    }
    (HERE / "logs" / "analyze_seed.json").write_text(json.dumps(out, indent=2))
    print("wrote logs/analyze_seed.json")


if __name__ == "__main__":
    main()
