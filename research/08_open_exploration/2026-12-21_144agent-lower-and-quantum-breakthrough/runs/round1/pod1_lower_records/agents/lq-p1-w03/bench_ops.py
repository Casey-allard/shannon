"""Microbenchmark incremental c-array update strategies (no output state needed)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common

N = common.N
nb = common.build_neighbors()
print('nb shape', nb.shape, nb.dtype)
rng = np.random.default_rng(0)

# Option A: numpy fancy indexing
c = np.zeros(N, dtype=np.int16)
a = int(rng.integers(N)); b = int(rng.integers(N))
t = time.perf_counter()
K = 20000
for _ in range(K):
    c[nb[a]] -= 1
    c[nb[b]] += 1
dt = time.perf_counter() - t
print(f'A numpy fancy index update: {K/dt:.0f} updates/s ({dt/K*1e6:.1f} us per pair)')

# Option B: pure python list of ints
nb_lists = nb.tolist()
c2 = [0] * N
t = time.perf_counter()
for _ in range(K):
    for u in nb_lists[a]:
        c2[u] -= 1
    for u in nb_lists[b]:
        c2[u] += 1
dt = time.perf_counter() - t
print(f'B python list loop update: {K/dt:.0f} updates/s ({dt/K*1e6:.1f} us per pair)')

# Option C: numpy take + put via c.view? test in-place on flat index
flat = nb.ravel()
c3 = np.zeros(N, dtype=np.int16)
base_a = a * 243; base_b = b * 243
t = time.perf_counter()
for _ in range(K):
    c3[flat[base_a:base_a+243]] -= 1
    c3[flat[base_b:base_b+243]] += 1
dt = time.perf_counter() - t
print(f'C slice+numpy fancy: {K/dt:.0f} updates/s ({dt/K*1e6:.1f} us per pair)')

# Option D: precompute list of arrays per vertex for lower indexing overhead
nb_rows = [nb[v] for v in range(N)]
t = time.perf_counter()
for _ in range(K):
    c[nb_rows[a]] -= 1
    c[nb_rows[b]] += 1
dt = time.perf_counter() - t
print(f'D row arrays: {K/dt:.0f} updates/s ({dt/K*1e6:.1f} us per pair)')
