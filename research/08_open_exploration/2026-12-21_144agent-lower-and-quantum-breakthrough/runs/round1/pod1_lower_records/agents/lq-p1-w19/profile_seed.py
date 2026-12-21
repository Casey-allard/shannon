"""Profile the d=8 M=12143 seed: coordinate marginals, 1D slices, 2D slices, conflicts.

Reads seeds read-only; writes only output_profile.json next to this script.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")


def load_seed(path):
    pts = []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(t) for t in s.split()]
            if len(row) != 8:
                raise ValueError(f"bad row {row!r}")
            pts.append(row)
    return np.array(pts, dtype=np.int64)


def cyc_dist(a, b):
    """cyclic distance mod 7"""
    d = np.abs(a - b)
    return np.minimum(d, 7 - d)


def conflict_matrix(P):
    n = P.shape[0]
    C = np.zeros((n, n), dtype=bool)
    for i in range(n):
        d = cyc_dist(P[i][None, :], P)
        C[i] = np.all(d <= 1, axis=1)
    np.fill_diagonal(C, False)
    return C


def main():
    P = load_seed(SEED)
    n, d = P.shape
    out = {
        "seed": "seeds/d8_M12143.txt",
        "n": int(n),
        "d": int(d),
        "distinct_points": int(len({tuple(r) for r in P.tolist()})),
        "in_range": bool(P.min() >= 0 and P.max() <= 6),
    }
    # 1D marginals for every coordinate
    marg = {}
    for c in range(d):
        counts = np.bincount(P[:, c], minlength=7).tolist()
        marg[str(c)] = counts
    out["coord_marginals"] = marg
    # 2D slice counts for every ordered coordinate pair
    pair_counts = {}
    for a in range(d):
        for b in range(a + 1, d):
            key = f"{a},{b}"
            counts = np.zeros((7, 7), dtype=np.int64)
            for x, y in zip(P[:, a], P[:, b]):
                counts[x, y] += 1
            pair_counts[key] = {
                "min": int(counts.min()),
                "max": int(counts.max()),
                "counts": counts.tolist(),
            }
    out["pair_slices"] = pair_counts
    # conflict check O(n^2) via broadcasting chunks
    nconf = 0
    deg = np.zeros(n, dtype=np.int64)
    for i0 in range(0, n, 256):
        i1 = min(n, i0 + 256)
        diff = np.abs(P[i0:i1, None, :] - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        conf = np.all(diff <= 1, axis=2)
        for r in range(i1 - i0):
            conf[r, i0 + r] = False
        nconf += int(conf.sum())
        deg[i0:i1] = conf.sum(axis=1)
    out["conflict_pairs_directed"] = nconf
    out["conflict_pairs_undirected"] = nconf // 2
    out["max_conflict_degree"] = int(deg.max())
    out["mean_conflict_degree"] = float(deg.mean())
    # slice profiles relative to coordinate 0 and coordinate 1
    for c in range(2):
        slices = []
        for v in range(7):
            sub = P[P[:, c] == v]
            slices.append({
                "value": v,
                "size": int(len(sub)),
                "other_coords": sorted(
                    [list(map(int, row)) for row in sub[:, [j for j in range(d) if j != c]].tolist()]
                )[:3],
            })
        out[f"slices_by_coord{c}"] = [{"value": v, "size": len(P[P[:, c] == v])} for v in range(7)]
    # fiber occupancy for coordinates 0 and 1: 49 fibers of size <=7
    fibers = {}
    for c in range(2):
        counts = {}
        for row in P.tolist():
            key = (row[c], tuple(row[:c] + row[c + 1:]))
            counts[key] = counts.get(key, 0) + 1
        hist = {}
        for v in counts.values():
            hist[str(v)] = hist.get(str(v), 0) + 1
        fibers[str(c)] = {"num_occupied_fibers": len(counts), "hist": hist}
    out["fiber_hist_by_coord"] = fibers
    with open(os.path.join(HERE, "output_profile.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("n =", n, "conflict_pairs =", nconf // 2, "max_deg =", int(deg.max()))
    for c in range(d):
        print("coord", c, "marginal", marg[str(c)])
    for c in range(2):
        print("fiber hist coord", c, fibers[str(c)])
    print("pair_slices min/max:")
    for k, v in pair_counts.items():
        print(" ", k, v["min"], v["max"])


if __name__ == "__main__":
    main()
