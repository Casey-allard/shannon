"""Benchmark flat-index neighbourhood update / gather strategies on Z_7^8."""
import itertools
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds', 'd8_M12143.txt'))
pts = Z.load_seed(SEED)
idx = Z.encode(pts)
forb = Z.build_forb_idx(idx)
M = len(pts)

# --- build offset tables ---
t0 = time.time()
OFF = np.array(list(itertools.product((-1, 0, 1), repeat=8)), dtype=np.int8)  # (6561,8)
assert OFF.shape == (6561, 8)
DW = (OFF.astype(np.int64) * Z.W8).sum(axis=1)  # raw flat delta
LO = [OFF[:, j] == -1 for j in range(8)]
HI = [OFF[:, j] == 1 for j in range(8)]
print("offset tables built in %.3fs" % (time.time() - t0))

cache = {}


def nbr_flat(c):
    """flat indices of N[c] for one coordinate vector c (int64 array len 8)."""
    key = 0
    mult = 1
    for j in range(8):
        v = int(c[j])
        b = 1 if v == 0 else (2 if v == 6 else 0)
        key += b * mult
        mult *= 3
    corr = cache.get(key)
    if corr is None:
        corr = np.zeros(6561, dtype=np.int64)
        for j in range(8):
            if c[j] == 0:
                corr[LO[j]] += 7 * Z.W8[j]
            elif c[j] == 6:
                corr[HI[j]] -= 7 * Z.W8[j]
        cache[key] = corr
    return int(Z.encode(c[None, :])[0]) + DW + corr


# correctness check on 200 random points: neighbourhood set equals brute decode
rng = np.random.default_rng(0)
for t in range(200):
    c = pts[rng.integers(M)]
    nf = nbr_flat(c)
    assert len(np.unique(nf)) == 6561
    # brute: coords of nf decoded must equal (c+delta)%7 for all delta
    dec = Z.decode(nf)
    d = (dec - c[None, :]) % 7
    assert set(np.unique(d)) <= {0, 1, 6}
    assert len(np.unique(d, axis=0)) == 6561
print("nbr_flat correctness OK on 200 random points; cache size", len(cache))

F = forb.copy()
coords = Z.decode(idx)

# warm cache
for c in coords[:500]:
    nbr_flat(c)

t1 = time.time()
n = 2000
for i in range(n):
    nf = nbr_flat(coords[i])
    F[nf] -= 1
dt = time.time() - t1
print(f"flat nbr + decrement: {dt*1e6/n:.1f} us/op ({(dt/n)**-1:.0f} ops/s)")

t1 = time.time()
for i in range(n):
    nf = nbr_flat(coords[i])
    s = int(F[nf].sum())
dt = time.time() - t1
print(f"flat nbr + gather sum: {dt*1e6/n:.1f} us/op")

t1 = time.time()
for i in range(n):
    nf = nbr_flat(coords[i])
dt = time.time() - t1
print(f"nbr_flat only: {dt*1e6/n:.1f} us/op")

# alternative: precompute all 6561*? no.  test np.take gather cost alone
nf = nbr_flat(coords[0])
t1 = time.time()
for i in range(2000):
    v = F[nf]
dt = time.time() - t1
print(f"F[nf] gather alone: {dt*1e6/2000:.1f} us/op")
t1 = time.time()
for i in range(2000):
    F[nf] -= 1
dt = time.time() - t1
print(f"F[nf] -= 1 scatter alone: {dt*1e6/2000:.1f} us/op")

# full rebuild via cached nbrs
t1 = time.time()
F2 = np.zeros(Z.TOTAL, dtype=np.uint16)
for c in coords:
    F2[nbr_flat(c)] += 1
print("full rebuild via flat nbrs: %.3fs" % (time.time() - t1),
      "matches:", bool((F2 == forb).all()))

# --- alternative scatter: 3-point separable via reshape + take? skip ---
# --- test np.add.at slower likely; test 8D view strided slices with wrap using roll?
off8 = np.zeros(8, dtype=np.int64)
print("done")
