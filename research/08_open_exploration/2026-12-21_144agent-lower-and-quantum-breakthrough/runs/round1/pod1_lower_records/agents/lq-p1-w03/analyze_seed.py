"""Analyze the read-only d=5 M=367 seed: slice structure and one-point extension data."""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import common

ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
SEED = os.path.join(ROOT, 'seeds', 'd5_M367.txt')

pts = common.load_seed(SEED)
ids = common.points_to_indices(pts)
print('seed points:', len(ids), 'unique:', len(set(ids.tolist())))
S = np.zeros(common.N, dtype=bool)
S[ids] = True
nb = common.build_neighbors()
c = np.zeros(common.N, dtype=np.int16)
for v in ids:
    c[nb[v]] += 1
print('seed energy (should be 0):', int((c[ids].astype(int) - 1).sum() // 2))
print('c on selected min/max:', int(c[ids].min()), int(c[ids].max()))
un = np.nonzero(~S)[0]
cu = c[un]
vals, cnts = np.unique(cu, return_counts=True)
print('c-distribution on unselected vertices:')
for v, k in zip(vals.tolist(), cnts.tolist()):
    print(f'  c={v}: {k}')
print('theta upper bound ^5 =', (7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))) ** 5)
print('M=368 rate =', 368 ** (1 / 5))
for ax in range(common.D):
    counts = np.zeros(7, dtype=int)
    for v in ids:
        counts[(v // common.POW7[ax]) % 7] += 1
    print(f'axis {ax} slice counts:', counts.tolist())

# 2-move extension test: swap a -> b where c[b]=1 (a = unique neighbour of b),
# then check whether some unselected x != b now has c'[x] = 0.
ones = un[cu == 1]
res = []
for b in ones:
    b = int(b)
    cand = nb[b][S[nb[b]]]
    assert len(cand) == 1
    a = int(cand[0])
    # x unselected, adjacent to a, with c[x] == 1 (so its only neighbour is a),
    # not adjacent to b (otherwise b would add a conflict to x)
    cand_x = nb[a][~S[nb[a]]]
    for x in cand_x:
        x = int(x)
        if x != b and c[x] == 1 and not common.adjacent(x, b):
            res.append((a, b, x))
print('total c=1 unselected:', len(ones), 'two-move extensions to 0-conflict 368:', len(res))
if res:
    print('examples:', res[:10])
out = {
    'seed_points': int(len(ids)),
    'seed_energy': 0,
    'unselected_c_histogram': {str(v): int(k) for v, k in zip(vals.tolist(), cnts.tolist())},
    'n_c1_unselected': int(len(ones)),
    'two_move_extensions_to_M368': len(res),
    'two_move_examples': res[:10],
}
with open(os.path.join(HERE, 'analyze_seed_output.json'), 'w') as f:
    json.dump(out, f, indent=1)
