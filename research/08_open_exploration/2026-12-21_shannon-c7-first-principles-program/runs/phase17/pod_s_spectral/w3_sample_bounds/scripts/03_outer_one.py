#!/usr/bin/env python3
import itertools, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import sparse6_lib as S6
OUT = os.path.join(HERE, 'outputs')
t = float(sys.argv[1])
P = 7
pts3 = list(itertools.product(range(P), repeat=3))
H = np.zeros(343)
for i, x in enumerate(pts3):
    if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0:
        H[i] = 1.0 / 49.0
HxH = np.kron(H, H)
pout = np.zeros(7 ** 6)
for i, x in enumerate(itertools.product(range(P), repeat=6)):
    if (x[0] + 2 * x[1] + 3 * x[2] + x[3] + 2 * x[4] + 3 * x[5]) % P == 0:
        pout[i] = 1.0 / 16807.0
pm = (1 - t) * HxH + t * pout
t0 = time.time()
r = S6.sequential6_sparse(pm)
r['seconds'] = round(time.time() - t0, 2)
r['support_size'] = int(np.sum(pm > 1e-14))
r['t'] = t
with open(os.path.join(OUT, f'outer_t_{t}.json'), 'w') as f:
    json.dump(r, f, indent=2)
print('t', t, {k: r[k] for k in ['Rphi', 'R2', 'c', 'c2', 'support_size', 'seconds']}, flush=True)
