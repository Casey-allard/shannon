"""Analyse the read-only d=7 M=3686 seed: verify, cover-count distribution, structure."""
import json
import sys
from pathlib import Path

import numpy as np

import d7lib

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d7_M3686.txt"
assert SEED.exists(), SEED

pts = d7lib.load_points_txt(SEED)
pts_arr = np.array(pts, dtype=np.int16)
flat = d7lib.points_to_flat(pts_arr)
print("seed points:", len(pts))
print("unique:", len(set(map(tuple, pts))))
ok, detail = d7lib.verify_two_methods(pts_arr)
print("verify_two_methods:", ok, json.dumps(detail)[:300])

occ = np.zeros(d7lib.N, dtype=np.int32)
occ[flat] = 1
cover = d7lib.cover_from_flat(flat)
print("cover sum:", int(cover.sum()), "expected:", len(pts) * 2187)
uniq, cnts = np.unique(cover, return_counts=True)
dist = {int(u): int(c) for u, c in zip(uniq, cnts)}
print("cover distribution (count: #vertices):")
for u in uniq:
    print("  cover=%2d : %8d" % (u, dist[int(u)]))
free = int(np.sum(cover == 0))
print("uncovered (free) vertices:", free, "=> seed maximal:", free == 0)

# slice statistics along each axis
print("\n1D slice counts along each of 7 axes:")
for ax in range(7):
    sl = pts_arr[:, ax]
    print("  axis %d:" % ax, [int((sl == k).sum()) for k in range(7)])

# private vertices: cover==1 vertices and their unique covering code point
priv = np.nonzero(cover == 1)[0]
print("\n#vertices cover==1:", len(priv))
# Private vertices of code point i are its box-neighbours with cover==1.
priv_owner_count = np.zeros(len(pts), dtype=np.int32)
for i, f in enumerate(flat):
    nb = d7lib.neighbors_of_flat(f)
    priv_owner_count[i] = int((cover[nb] == 1).sum())
assert int(priv_owner_count.sum()) == len(priv), (priv_owner_count.sum(), len(priv))
print("private-vertex count per code point: min %d max %d mean %.2f" % (
    priv_owner_count.min(), priv_owner_count.max(), priv_owner_count.mean()))
vals, cc = np.unique(priv_owner_count, return_counts=True)
print("histogram private-count:", {int(a): int(b) for a, b in zip(vals, cc)})

# pairwise coordinate difference coverage: is every offset used?
print("\nCover distribution summary saved to structure.json")
summary = {
    "seed": str(SEED),
    "M": len(pts),
    "verify_ok": bool(ok),
    "verify_detail": detail,
    "cover_sum": int(cover.sum()),
    "free_vertices": free,
    "cover_distribution": dist,
    "slice_counts": [[int((pts_arr[:, ax] == k).sum()) for k in range(7)] for ax in range(7)],
    "private_vertices": int(len(priv)),
    "private_owner_min": int(priv_owner_count.min()),
    "private_owner_max": int(priv_owner_count.max()),
    "private_owner_mean": float(priv_owner_count.mean()),
    "private_owner_hist": {int(a): int(b) for a, b in zip(vals, cc)},
}
(HERE / "analyze_seed_output.json").write_text(json.dumps(summary, indent=1) + "\n")
