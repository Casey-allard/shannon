#!/usr/bin/env python3
"""Analyze START_d6_M1120.json: exact verification, maximality, cover, pool sizes for moves."""
import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import d6common as C  # noqa: E402


def compute_cover(idx_list):
    cover = np.zeros(C.N, dtype=np.int16)
    for idx in idx_list:
        cover[C.neigh_indices(C.decode(int(idx)))] += 1
    return cover


def pool_for_F(cover, F_idx):
    cf = np.zeros(C.N, dtype=np.int16)
    for idx in F_idx:
        cf[C.neigh_indices(C.decode(int(idx)))] += 1
    return np.flatnonzero(cf == cover)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=20261221)
    args = ap.parse_args()
    t0 = time.perf_counter()
    obj, pts = C.load_points_json(args.start)
    v = C.verify_points(pts, claimed_M=len(pts))
    raw = open(args.start, "rb").read()
    out = {
        "start_path": args.start,
        "start_file_sha256": hashlib.sha256(raw).hexdigest(),
        "start_witness_id": obj.get("witness_id"),
        "start_claimed_M": obj.get("claimed_M"),
        "independent_verification": v,
    }
    idx = np.array([C.encode(p) for p in pts], dtype=np.int64)
    in_set = np.zeros(C.N, dtype=bool)
    in_set[idx] = True
    cover = compute_cover(idx)
    # maximality: every allowed (cover==0) vertex must be in the set
    allowed_no_fix = np.flatnonzero(cover == 0)
    addable = np.flatnonzero((cover == 0) & (~in_set))
    out["cover_stats"] = {
        "max_cover": int(cover.max()),
        "cover0_count": int(np.sum(cover == 0)),
        "addable_vertices_not_in_set": int(len(addable)),
        "addable_examples": [list(C.decode(int(j))) for j in addable[:10]],
        "set_is_maximal": bool(len(addable) == 0),
        "cover1_count": int(np.sum(cover == 1)),
        "cover1_not_in_set": int(np.sum((cover == 1) & (~in_set))),
    }
    # coordinate distributions
    arr = np.array(pts, dtype=np.int8)
    out["coord_histograms"] = [np.bincount(arr[:, i], minlength=7).tolist() for i in range(6)]
    # pairwise min distance already verified 0 conflicts; report neighbor spacing stats
    rng = np.random.default_rng(args.seed)
    pool_stats = {"random_F": {}, "spatial_ball_F": {}, "slices": {}}
    for k in [1, 2, 4, 8, 16, 32, 64, 128]:
        sizes = []
        nrep = 8 if k <= 64 else 3
        for _ in range(nrep):
            F = rng.choice(idx, size=k, replace=False)
            allowed = pool_for_F(cover, F)
            sizes.append(int(len(allowed)))
        pool_stats["random_F"][str(k)] = {
            "sizes": sizes,
            "min": int(min(sizes)),
            "mean": float(np.mean(sizes)),
            "max": int(max(sizes)),
            "extra_over_k": [s - k for s in sizes],
        }
    # spatial ball around random set points: take k nearest current points by torus L_inf distance
    coords = C.coords_array()
    for k in [8, 16, 32, 64]:
        sizes = []
        for _ in range(3):
            center = pts[int(rng.integers(len(pts)))]
            dvec = np.abs(arr.astype(np.int16) - np.array(center, dtype=np.int16)) % 7
            cyc = np.minimum(dvec, 7 - dvec)
            dist = cyc.max(axis=1)
            order = np.argsort(dist, kind="stable")[:k]
            F = idx[order]
            allowed = pool_for_F(cover, F)
            sizes.append(int(len(allowed)))
        pool_stats["spatial_ball_F"][str(k)] = {"sizes": sizes,
                                                "extra_over_k": [s - k for s in sizes]}
    # slices: F = all points with given fixed coordinates equal to values
    for ndim in [1, 2]:
        counts = []
        pool_sizes = []
        if ndim == 1:
            choices = [((i,), (a,)) for i in range(6) for a in range(7)]
        else:
            import itertools
            choices = [((i, j), (a, b)) for i in range(6) for j in range(i + 1, 6)
                       for a in range(7) for b in range(7)]
        # sample to limit runtime
        sample = choices if len(choices) <= 60 else [choices[t] for t in rng.choice(len(choices), 60, replace=False)]
        for fixc, vals in sample:
            mask = np.ones(len(pts), dtype=bool)
            for c, val in zip(fixc, vals):
                mask &= (arr[:, c] == val)
            F = idx[mask]
            allowed = pool_for_F(cover, F)
            counts.append(int(len(F)))
            pool_sizes.append(int(len(allowed)))
        pool_stats["slices"][f"{ndim}d_sampled{len(counts)}"] = {
            "F_size_min": int(min(counts)), "F_size_mean": float(np.mean(counts)),
            "F_size_max": int(max(counts)),
            "pool_min": int(min(pool_sizes)), "pool_mean": float(np.mean(pool_sizes)),
            "pool_max": int(max(pool_sizes)),
            "pool_minus_F_max": int(max(np.array(pool_sizes) - np.array(counts))),
            "samples": [[counts[t], pool_sizes[t]] for t in range(min(12, len(counts)))],
        }
    out["pool_stats"] = pool_stats
    out["seconds"] = time.perf_counter() - t0
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    sys.exit(main())
