"""Diagnostics on the Round-2 d=6 M=1120 start witness.

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
R2 = os.path.normpath(os.path.join(HERE, '..', '..'))
START = os.path.join(R2, 'START_d6_M1120.json')
WORK = os.path.join(HERE, 'work')
OUT = os.path.join(WORK, 'seed_diagnostics.json')

t0 = time.time()
with open(START, 'rb') as f:
    raw = f.read()
sha = hashlib.sha256(raw).hexdigest()
pts = Z.load_points(START)
M = len(pts)
idx = Z.encode(pts)
assert len(set(idx.tolist())) == M, "duplicate points"
forb = Z.build_forb_idx(idx)
print(f"START sha256={sha}")
print(f"M={M} d={Z.D} TOTAL={Z.TOTAL} forb built in {time.time()-t0:.3f}s")
f_occ = forb[idx]
print("forb on occupied: min/max/sum =", int(f_occ.min()), int(f_occ.max()), int(f_occ.sum()))
assert int(f_occ.max()) == 1 and int(f_occ.min()) == 1, "start not independent!"
print("max forb overall:", int(forb.max()))
hist = np.bincount(forb.ravel()).astype(np.int64)
print("forb histogram:")
for c in range(0, min(16, len(hist))):
    print(f"  forb={c}: {int(hist[c])}")
print("  total forb<=5:", int(hist[:6].sum()), " <=10:", int(hist[:11].sum()),
      " <=20:", int(hist[:21].sum()))
print("free (forb=0) count:", int(hist[0]))
for j in range(Z.D):
    print(f"coord {j} slice counts:", np.bincount(pts[:, j], minlength=7).tolist())

# benchmark flat neighbourhood updates
nbr = Z.Nbr()
F = forb.copy()  # flat copy
coords = Z.decode(idx)
for c in coords[:300]:
    nbr(int(Z.encode(c[None, :])[0]), c)
NB = min(2000, M)
t1 = time.time()
for i in range(NB):
    nf = nbr(int(idx[i]), coords[i])
    F[nf] -= 1
dt = time.time() - t1
print(f"flat nbr + decrement: {dt*1e6/NB:.1f} us/op")
t1 = time.time()
for i in range(NB):
    nf = nbr(int(idx[i]), coords[i])
    s = int(F[nf].sum())
print(f"flat nbr + gather sum: {(time.time()-t1)*1e6/NB:.1f} us/op")

# exclusive candidates per x
F[:] = forb
excl = np.zeros(M, dtype=np.int64)
for i, c in enumerate(coords):
    nf = nbr(int(idx[i]), c)
    excl[i] = int((F[nf] == 1).sum())
print("exclusive (forb==1) points per x: total", int(excl.sum()), "max", int(excl.max()),
      "mean", float(excl.mean()))
print("  hist of exclusive count per x (first 12):", np.bincount(excl)[:12].tolist())
# how many occupied x are themselves counted? each x counts itself (forb[x]=1)
print("  non-occupied exclusive candidates:", int(excl.sum()) - M)

out = {
    "start_path": START, "start_sha256": sha, "M": M, "d": Z.D,
    "forb_hist": [int(x) for x in hist[:40]],
    "max_forb": int(forb.max()), "free_count": int(hist[0]),
    "exclusive_total": int(excl.sum()), "exclusive_nonoccupied": int(excl.sum()) - M,
    "exclusive_per_x_hist": [int(x) for x in np.bincount(excl)[:12]],
    "coord_slice_counts": [np.bincount(pts[:, j], minlength=7).tolist() for j in range(Z.D)],
}
with open(OUT, 'w') as f:
    json.dump(out, f, indent=1)
print("wrote", OUT)
