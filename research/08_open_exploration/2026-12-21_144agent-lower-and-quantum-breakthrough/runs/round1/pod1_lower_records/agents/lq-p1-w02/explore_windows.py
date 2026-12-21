"""Measure destroy/freed-pool sizes for structured LNS moves on M=367:
   - cyclic L_infinity ball of radius r around every center c
   - coordinate slabs (width w)
   - k nearest selected points to random centers
"""
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d5lib as L

SEED = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))
RNG = np.random.default_rng(12345)


def main():
    t0 = time.time()
    pts = sorted(L.load_points_txt(SEED))
    ids = L.points_to_ids(pts)
    balls = L.build_ball_table()
    digits = np.empty((L.N, L.D), dtype=np.int8)
    t = np.arange(L.N, dtype=np.int32)
    for j in range(L.D - 1, -1, -1):
        digits[:, j] = t % 7
        t //= 7
    cnt = np.zeros(L.N, dtype=np.int16)
    for p in ids:
        cnt[balls[p]] += 1
    sel = np.array(ids, dtype=np.int32)
    sel_digits = digits[sel]

    def cyc_dist_mat(center_digits):
        d = np.abs(digits.astype(np.int16) - center_digits[None, :])
        d = np.minimum(d, 7 - d)
        return d

    report = {}

    # 1. all radius-2 balls around all 16807 centers
    R_sizes = []
    F_sizes = []
    examples = []
    for c in range(L.N):
        cd = digits[c].astype(np.int16)
        d = cyc_dist_mat(cd)
        inball = (d.max(axis=1) <= 2)
        R = np.flatnonzero(inball[sel])
        # freed: cnt2 = cnt - contributions of R
        cnt2 = cnt.copy()
        for j in R:
            cnt2[balls[ids[j]]] -= 1
        F = np.flatnonzero(cnt2 == 0)
        R_sizes.append(len(R))
        F_sizes.append(len(F))
        if len(examples) < 5:
            examples.append((c, len(R), len(F)))
        if c % 2000 == 0:
            print(f"  radius2 c={c} elapsed {time.time()-t0:.1f}s", flush=True)
    R_sizes = np.array(R_sizes)
    F_sizes = np.array(F_sizes)
    print("radius-2 ball destroy over all centers:")
    print("  |R| min/med/mean/max:", R_sizes.min(), np.median(R_sizes), R_sizes.mean(), R_sizes.max())
    print("  |F| min/med/mean/max:", F_sizes.min(), np.median(F_sizes), F_sizes.mean(), F_sizes.max())
    print("  |R| hist:", {int(k): int(v) for k, v in enumerate(np.bincount(R_sizes)) if v})
    print("  |F| hist deciles:", np.percentile(F_sizes, [0, 1, 5, 25, 50, 75, 95, 99, 100]).tolist())
    print("  |F|-|R| min/med/max:", (F_sizes - R_sizes).min(), np.median(F_sizes - R_sizes), (F_sizes - R_sizes).max())
    report["radius2"] = {
        "n": int(len(R_sizes)),
        "R_min": int(R_sizes.min()), "R_med": float(np.median(R_sizes)), "R_mean": float(R_sizes.mean()), "R_max": int(R_sizes.max()),
        "R_hist": {int(k): int(v) for k, v in enumerate(np.bincount(R_sizes)) if v},
        "F_min": int(F_sizes.min()), "F_med": float(np.median(F_sizes)), "F_mean": float(F_sizes.mean()), "F_max": int(F_sizes.max()),
        "F_percentiles": np.percentile(F_sizes, [0, 1, 5, 25, 50, 75, 95, 99, 100]).tolist(),
        "diff_min": int((F_sizes - R_sizes).min()), "diff_med": float(np.median(F_sizes - R_sizes)), "diff_max": int((F_sizes - R_sizes).max()),
    }

    # 2. slabs/fibers: fix subset of coords to specific values in a set
    def destroy_stats(coord_sets):
        """coord_sets: list of (coord_index, allowed_values) constraints."""
        mask = np.ones(L.N, dtype=bool)
        for ci, vals in coord_sets:
            mask &= np.isin(digits[:, ci], list(vals))
        R = np.flatnonzero(mask[sel])
        cnt2 = cnt.copy()
        for j in R:
            cnt2[balls[ids[j]]] -= 1
        F = np.flatnonzero(cnt2 == 0)
        return len(R), len(F)

    # 4D fibers x_k = a
    stats4 = [destroy_stats([(k, [a])]) for k in range(L.D) for a in range(7)]
    print("4D fibers (x_k=a): (|R|,|F|) ranges:", min(s[0] for s in stats4), max(s[0] for s in stats4), "/", min(s[1] for s in stats4), max(s[1] for s in stats4))
    report["4d_fibers"] = {"R_range": [min(s[0] for s in stats4), max(s[0] for s in stats4)], "F_range": [min(s[1] for s in stats4), max(s[1] for s in stats4)], "all": stats4}

    # slabs width 2 and 3 consecutive in one coordinate
    stats_w2 = [destroy_stats([(k, [(a + j) % 7 for j in range(2)])]) for k in range(L.D) for a in range(7)]
    stats_w3 = [destroy_stats([(k, [(a + j) % 7 for j in range(3)])]) for k in range(L.D) for a in range(7)]
    print("slab width2: |R| range", min(s[0] for s in stats_w2), max(s[0] for s in stats_w2), "|F| range", min(s[1] for s in stats_w2), max(s[1] for s in stats_w2))
    print("slab width3: |R| range", min(s[0] for s in stats_w3), max(s[0] for s in stats_w3), "|F| range", min(s[1] for s in stats_w3), max(s[1] for s in stats_w3))
    report["slabs_w2"] = stats_w2
    report["slabs_w3"] = stats_w3

    # 3D fibers: fix two coords
    stats3 = [destroy_stats([(k, [a]), (l, [b])]) for k in range(L.D) for l in range(k + 1, L.D) for a in range(7) for b in range(7)]
    print("3D fibers (two fixed coords): |R| range", min(s[0] for s in stats3), max(s[0] for s in stats3), "|F| range", min(s[1] for s in stats3), max(s[1] for s in stats3))
    print("  |R| hist:", {int(k): int(v) for k, v in enumerate(np.bincount([s[0] for s in stats3])) if v})
    print("  |F| hist:", {int(k): int(v) for k, v in enumerate(np.bincount([s[1] for s in stats3])) if v})
    report["3d_fibers"] = {"n": len(stats3), "R_range": [min(s[0] for s in stats3), max(s[0] for s in stats3)], "F_range": [min(s[1] for s in stats3), max(s[1] for s in stats3)], "all": stats3}

    # 2D fibers: fix three coords
    stats2 = []
    for k in range(L.D):
        for l in range(k + 1, L.D):
            for m in range(l + 1, L.D):
                for a in range(7):
                    for b in range(7):
                        for cval in range(7):
                            stats2.append(destroy_stats([(k, [a]), (l, [b]), (m, [cval])]))
    print("2D fibers (three fixed coords): |R| range", min(s[0] for s in stats2), max(s[0] for s in stats2), "|F| range", min(s[1] for s in stats2), max(s[1] for s in stats2))
    print("  |R| hist:", {int(k): int(v) for k, v in enumerate(np.bincount([s[0] for s in stats2])) if v})
    print("  |F| hist:", {int(k): int(v) for k, v in enumerate(np.bincount([s[1] for s in stats2])) if v})
    report["2d_fibers"] = {"n": len(stats2), "R_range": [min(s[0] for s in stats2), max(s[0] for s in stats2)], "F_range": [min(s[1] for s in stats2), max(s[1] for s in stats2)]}

    # k nearest selected points to random centers
    print("k nearest selected to random centers:")
    for k in [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 30, 40, 50, 68]:
        Rs = []
        Fs = []
        for _ in range(100):
            c = int(RNG.integers(0, L.N))
            cd = digits[c].astype(np.int16)
            d = np.abs(sel_digits.astype(np.int16) - cd[None, :])
            d = np.minimum(d, 7 - d)
            dist = d.max(axis=1)
            order = np.argsort(dist, kind="stable")[:k]
            R = order
            cnt2 = cnt.copy()
            for j in R:
                cnt2[balls[ids[j]]] -= 1
            F = np.flatnonzero(cnt2 == 0)
            Rs.append(len(R)); Fs.append(len(F))
        print(f"  k={k}: |F| min/mean/max = {min(Fs)}/{np.mean(Fs):.1f}/{max(Fs)}")
        report[f"knearest_{k}"] = {"k": k, "F_min": int(min(Fs)), "F_mean": float(np.mean(Fs)), "F_max": int(max(Fs)), "F_values": Fs}

    report["elapsed_sec"] = time.time() - t0
    with open(os.path.join(HERE, "outputs", "window_exploration.json"), "w") as f:
        json.dump(report, f, indent=1)
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
