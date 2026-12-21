#!/usr/bin/env python3
"""Explore tight voids (Phi=1) of the d6 M=1118 seed and test exact
1-for-2 / small LNS exchanges.

Builds the coverer sets C(x) = {y in I : x - y in {-1,0,1}^6} for every x in Z_7^6
from the seed, then:
  * groups non-seed tight points (Phi=1) by their unique coverer p in I;
  * checks whether removing p and adding any compatible pair of its tight points
    yields a 0-conflict set of size 1119;
  * reports counts and the compatibility graph among each T_p.

Read-only inputs; writes output_tight_analysis.json in this dir only.
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d6_M1118.txt"))
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
N = 7 ** D


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            assert len(parts) == D
            pts.append(tuple(int(p) for p in parts))
    return pts


def main():
    t0 = time.time()
    pts = load_seed(SEED)
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int64)
    seed_flat = pts_arr @ POW7
    coords = np.moveaxis(np.indices((7,) * D, dtype=np.int8), 0, -1).reshape(N, D).astype(np.int64)
    vals = np.array([6, 0, 1], dtype=np.int64)
    meshes = np.meshgrid(*([vals] * D), indexing="ij")
    offs = np.stack([m.ravel() for m in meshes], axis=1)

    # all incidences (y -> x = y+s)
    x_all = (((pts_arr[:, None, :] + offs[None, :, :]) % 7) @ POW7).reshape(-1).astype(np.int32)
    y_all = np.repeat(np.arange(M, dtype=np.int32), offs.shape[0])
    order = np.argsort(x_all, kind="stable")
    xs = x_all[order]
    ys = y_all[order]
    phi = np.bincount(xs, minlength=N).astype(np.int64)
    # CSR offsets
    offs_csr = np.zeros(N + 1, dtype=np.int64)
    np.cumsum(phi, out=offs_csr[1:])
    assert int(offs_csr[-1]) == M * offs.shape[0]
    print("incidences built %.2fs" % (time.time() - t0))

    seed_set = set(int(v) for v in seed_flat)
    # tight non-seed points (Phi=1 and not in I)
    tight_idx = np.flatnonzero(phi == 1)
    tight_nonseed = np.array([i for i in tight_idx if int(i) not in seed_set], dtype=np.int64)
    print("Phi=1 points:", len(tight_idx), "seed points:", M, "tight non-seed:", len(tight_nonseed))

    # coverer of each tight non-seed point
    coverer = ys[offs_csr[tight_nonseed]].astype(np.int64)
    # confirm unique
    assert np.array_equal(offs_csr[tight_nonseed + 1] - offs_csr[tight_nonseed], np.ones(len(tight_nonseed)))

    # group by coverer
    groups = {}
    for x, p in zip(tight_nonseed.tolist(), coverer.tolist()):
        groups.setdefault(int(p), []).append(int(x))
    sizes = np.array([len(v) for v in groups.values()])
    print("coverers with >=1 tight point:", len(groups))
    print("T_p size histogram:", {int(k): int(v) for k, v in zip(*np.unique(sizes, return_counts=True))})
    max_k = int(sizes.max()) if len(sizes) else 0
    print("max |T_p| =", max_k)
    for p in sorted(groups, key=lambda q: -len(groups[q]))[:15]:
        print("  p=%d (%s) |T_p|=%d" % (p, tuple(pts_arr[p].tolist()), len(groups[p])))

    # pairwise conflict check among T_p: conflict iff difference in {-1,0,1}^6
    # exact: for each pair compute cyclic distance per coordinate: conflict iff all <=1
    def is_conflict(a, b):
        ca = coords[a]
        cb = coords[b]
        diff = (ca - cb) % 7
        # cyclic distance <=1 iff diff in {0,1,6}; conflict iff all coords in {0,1,6}
        return bool(np.all((diff == 0) | (diff == 1) | (diff == 6)))

    def is_conflict_mask(idx_list):
        c = coords[np.array(idx_list, dtype=np.int64)]
        k = len(c)
        if k < 2:
            return np.zeros((k, k), dtype=bool)
        diff = (c[:, None, :] - c[None, :, :]) % 7
        return np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)

    gains = []
    for p, ts in groups.items():
        if len(ts) < 2:
            continue
        cm = is_conflict_mask(ts)
        np.fill_diagonal(cm, False)
        # any compatible pair? (~cm off-diagonal; diagonal was cleared so ~diag is True!)
        ki = np.eye(len(ts), dtype=bool)
        if np.any((~cm) & (~ki)):
            gains.append((p, ts, cm))
    print("coverers p whose T_p contains a compatible pair (1-for-2 -> M=1119):", len(gains))
    out_groups = {
        "M": M,
        "tight_nonseed_count": int(len(tight_nonseed)),
        "tight_total_phi1_count": int(len(tight_idx)),
        "coverers_with_tight": int(len(groups)),
        "Tp_size_histogram": {str(int(k)): int(v) for k, v in zip(*np.unique(sizes, return_counts=True))},
        "max_Tp_size": max_k,
        "top_Tp": [
            {"seed_index": int(p), "seed_point": [int(v) for v in pts_arr[p]], "size": len(groups[p])}
            for p in sorted(groups, key=lambda q: -len(groups[q]))[:20]
        ],
        "one_for_two_compatible_coverers": len(gains),
    }
    with open(os.path.join(HERE, "output_tight_analysis.json"), "w") as f:
        json.dump(out_groups, f, indent=2, sort_keys=True)
    print("done %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
