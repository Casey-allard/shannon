"""Diagnostic on the d=8 M=12143 seed: load, exact-build forbidden counts,
histogram, low-forbidden candidate counts, benchmark neighbourhood updates.

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(
    HERE, '..', '..', '..', '..', '..', 'seeds', 'd8_M12143.txt'))
OUT = os.path.join(HERE, 'work', 'seed_diagnostics.json')

t0 = time.time()
pts = Z.load_seed(SEED)
M = len(pts)
idx = Z.encode(pts)
assert len(set(idx.tolist())) == M, "duplicate seed points"
forb = Z.build_forb_idx(idx)
t_build = time.time() - t0
print(f"seed M={M} built forb in {t_build:.3f}s")
# exactness checks on the dense array
f_occ = forb[idx]
print("forb on occupied: min/max/sum =", int(f_occ.min()), int(f_occ.max()), int(f_occ.sum()))
assert int(f_occ.max()) == 1 and int(f_occ.min()) == 1, "seed not independent!"
print("max forb overall:", int(forb.max()))

hist = np.bincount(forb.ravel()).astype(np.int64)
print("forb histogram (count=number of grid points with that forb):")
for c in range(0, 12):
    print(f"  forb={c}: {int(hist[c])}")
print("  total forb<=5:", int(hist[:6].sum()), " <=10:", int(hist[:11].sum()),
      " <=20:", int(hist[:21].sum()))
print("free (forb=0) count:", int(hist[0]))

# occupancy per coordinate / fibration
for j in range(8):
    cnt = np.bincount(pts[:, j], minlength=7)
    print(f"coord {j} slice counts: {cnt.tolist()}")

# pairwise conflict self-check (only on a sample then full via forb argument):
# independent iff every occupied point has forb==1 (since forb counts all S in N[x]).
print("independent verified by forb[occupied]==1:", bool((forb[idx] == 1).all()))
print("independent verified by direct pair check: skipped (O(M^2) too slow);")
print("  independent iff forb[occupied]==1 exactly (N[x] contains x).")

# Benchmark np.ix_ neighbourhood updates
F = forb.reshape((Z.SEVEN,) * Z.D)
forb0 = forb.copy()
rng = np.random.default_rng(1)
sample = idx[rng.choice(M, size=2000, replace=False)]
coords = Z.decode(sample)
t1 = time.time()
tmpl = np.array([-1, 0, 1], dtype=np.int64)
for c in coords[:1000]:
    ix = tuple((c[j] + tmpl) % 7 for j in range(8))
    F[np.ix_(*ix)] -= 1
dt = time.time() - t1
print(f"np.ix_ neighbourhood update: 1000 ops in {dt*1000:.1f} ms -> {dt*1e6/1000:.1f} us/op")

# restore
F[:] = forb0.reshape((Z.SEVEN,) * Z.D)
print("restored == original:", bool((forb == forb0).all()))

# Exclusive candidate counts: for each x in S, points p with forb[p]==1 and p!=x
# are candidates p whose unique conflict is some occupied point.  Find them by
# scanning occupied neighbourhoods: a point with forb==1 is inside N[x] for its
# unique x.  Recover x for each forb==1 candidate.
low1 = np.flatnonzero(forb.ravel() == 1)
low1c = Z.decode(low1)
low1set = set(low1.tolist())
print("points with forb==1:", len(low1), " of which occupied:", M)
# map each forb==1 point to its unique conflicting occupied point by scanning its N
# (use dict from flat idx to position in S)
pos = {int(v): i for i, v in enumerate(idx.tolist())}
# neighbourhood flat offsets in big-endian: sum delta_j * W8[j]
offs = np.array([-1, 0, 1], dtype=np.int64)
delta_w = np.array([[a * Z.W8[j] for j in range(8)] for a in (-1, 0, 1)])
# easier: for each low1 point decode and lookup its 6561 neighbours in pos (slow).
# Instead, for each occupied x, count how many of its 6561 neighbours have forb==1.
excl_cnt = np.zeros(M, dtype=np.int64)
tmpl = np.array([-1, 0, 1], dtype=np.int64)
for i, c in enumerate(Z.decode(idx)):
    ix = tuple((c[j] + tmpl) % 7 for j in range(8))
    sub = F[np.ix_(*ix)]
    excl_cnt[i] = int((sub == 1).sum())
print("exclusive (forb==1) points per occupied x: total", int(excl_cnt.sum()),
      "max", int(excl_cnt.max()), "mean", float(excl_cnt.mean()))
print("  x with >=1 exclusive:", int((excl_cnt >= 1).sum()),
      " >=2:", int((excl_cnt >= 2).sum()), " >=3:", int((excl_cnt >= 3).sum()),
      " >=5:", int((excl_cnt >= 5).sum()))
hist_ex = np.bincount(excl_cnt)
print("  hist of exclusive count per x (first 12):", hist_ex[:12].tolist())

out = {
    "M": M,
    "build_seconds": round(t_build, 3),
    "forb_hist_0_to_20": [int(x) for x in hist[:21]],
    "max_forb": int(forb.max()),
    "free_count": int(hist[0]),
    "exclusive_per_x_hist_0_to_11": [int(x) for x in hist_ex[:12]],
    "exclusive_total": int(excl_cnt.sum()),
    "exclusive_max": int(excl_cnt.max()),
    "coord_slice_counts": [np.bincount(pts[:, j], minlength=7).tolist() for j in range(8)],
    "update_us_per_op": round(dt * 1e6 / 1000, 1),
}
with open(OUT, 'w') as f:
    json.dump(out, f, indent=1)
print("wrote", OUT)
