"""Smoke test + throughput benchmark of the vectorized PT engine."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common
from pt_engine import PT

R = int(sys.argv[1]) if len(sys.argv) > 1 else 128
steps = int(sys.argv[2]) if len(sys.argv) > 2 else 200
L = int(sys.argv[3]) if len(sys.argv) > 3 else 16
C = R // L
temps = np.geomspace(0.15, 3.0, L)
temps = np.repeat(temps, C)
M = 368
nb = common.build_neighbors()
rng = np.random.default_rng(7)
t0 = time.perf_counter()
pt = PT(nb, R, M, temps, rng)
print('init time', time.perf_counter() - t0)
print('initial E histogram:', {int(v): int(k) for v, k in zip(*np.unique(pt.E, return_counts=True))})
t0 = time.perf_counter()
for s in range(steps):
    mn, na = pt.step()
dt = time.perf_counter() - t0
print(f'{steps} vectorized steps, R={R}: {dt/steps*1e3:.2f} ms/step, {R*steps/dt:.0f} replica-moves/s')
print('E after:', pt.E.min(), pt.E.mean(), pt.E.max())
# consistency: recompute energy/c for a few replicas
for r in [0, R // 2, R - 1]:
    ids = pt.sel[r]
    S = np.zeros(common.N, dtype=bool)
    S[ids] = True
    cc = np.zeros(common.N, dtype=np.int16)
    for v in ids:
        cc[nb[v]] += 1
    e = int((cc[ids].astype(np.int64) - 1).sum() // 2)
    print('row', r, 'E stored', int(pt.E[r]), 'E recomputed', e,
          'c ok', bool(np.array_equal(cc, pt.c[r])), 'S ok', bool(np.array_equal(S, pt.S[r])))
