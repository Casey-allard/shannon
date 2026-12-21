"""Random greedy maximal independent sets in Z_7^5: size statistics."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common

N = common.N
nb = common.build_neighbors()
rng = np.random.default_rng(12345)
K = int(sys.argv[1]) if len(sys.argv) > 1 else 20
sizes = []
t0 = time.perf_counter()
for trial in range(K):
    c = np.zeros(N, dtype=np.int16)
    chosen = []
    order = rng.permutation(N)
    for v in order:
        if c[v] == 0:
            chosen.append(int(v))
            c[nb[v]] += 1
    sizes.append(len(chosen))
print(f'{K} random greedy sets: min={min(sizes)} max={max(sizes)} mean={np.mean(sizes):.2f}')
print('sizes:', sizes)
print('time', time.perf_counter() - t0)
