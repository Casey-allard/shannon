"""Smoke test + throughput benchmark of the bitset PT engine."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common
from pt_bits import PTBits, build_masks, W

R = int(sys.argv[1]) if len(sys.argv) > 1 else 128
steps = int(sys.argv[2]) if len(sys.argv) > 2 else 200
L = int(sys.argv[3]) if len(sys.argv) > 3 else 16
C = R // L
M = 368
t0 = time.perf_counter()
masks, nb = build_masks()
print('mask build', time.perf_counter() - t0)
temps = np.repeat(np.geomspace(0.15, 3.0, L), C)
rng = np.random.default_rng(7)
t0 = time.perf_counter()
pt = PTBits(masks, nb, R, M, temps, rng)
print('init time', time.perf_counter() - t0)
print('initial E histogram:', {int(v): int(k) for v, k in zip(*np.unique(pt.E, return_counts=True))})
# verify initialization
for r in [0, R // 2, R - 1]:
    ids = pt.sel[r].astype(np.int64)
    cc = np.zeros(common.N, dtype=np.int16)
    for v in ids:
        cc[nb[v]] += 1
    e = int((cc[ids].astype(np.int64) - 1).sum() // 2)
    S = np.zeros(common.N, dtype=bool); S[ids] = True
    print('row', r, 'E stored', int(pt.E[r]), 'E recomputed', e, 'occ ok', bool(np.array_equal(S, pt.occ[r] == 1)))
t0 = time.perf_counter()
for s in range(steps):
    delta, acc = pt.step()
dt = time.perf_counter() - t0
print(f'{steps} bitset steps, R={R}: {dt/steps*1e3:.3f} ms/step, {R*steps/dt:.0f} replica-moves/s')
print('E after:', pt.E.min(), pt.E.mean(), pt.E.max(), 'mean acc', acc.mean())
# full consistency check: recompute E from bits
for r in [0, R // 2, R - 1]:
    ids = np.nonzero(pt.occ[r] == 1)[0]
    b = pt.bits[r]
    s = sum(int(np.bitwise_count(b & masks[a]).sum()) for a in ids)
    print('row', r, 'E stored', int(pt.E[r]), 'E recomputed', (s - len(ids)) // 2)
