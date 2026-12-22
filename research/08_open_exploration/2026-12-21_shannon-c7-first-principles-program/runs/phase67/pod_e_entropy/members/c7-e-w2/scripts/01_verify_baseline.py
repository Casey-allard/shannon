"""01_verify_baseline.py -- verify pinned n18 record baseline with fast evaluator,
cross-check against Phase66 independent lib_eval (separate implementation),
validate vectorized phi7 vs scalar phi_exact, and benchmark component timings."""
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
os.makedirs(OUT, exist_ok=True)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

# Phase66 w2 independent evaluator (read-only import from prior phase path)
P66 = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
spec2 = importlib.util.spec_from_file_location('lib_eval66', P66)
lib66 = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(lib66)

K15 = [
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
]
K18 = [row + [0, 0, 0] for row in K15] + [[0] * 15 + [1, 2, 3]]

res = {}
# ---- phi7 validation ----
rng = np.random.default_rng(20261267)
grid = list(np.linspace(1.0 / 7.0, 1.0, 400)) + list(1.0 / np.arange(1, 8)) + list(np.linspace(1.0 / 3.0, 0.5, 200)) + list(np.linspace(1 / 7.0, 1 / 3.0, 200))
grid = np.array([min(1.0, max(1.0 / 7.0, x)) for x in grid])
a = lib.phi7(grid)
b = np.array([lib66.phi_exact(x) for x in grid])
res['phi7_check'] = {'max_abs_diff': float(np.max(np.abs(a - b))), 'n_points': int(len(grid))}

# ---- baseline eval ----
t0 = time.perf_counter()
rec = lib.evaluate(K18)
t1 = time.perf_counter()
print('baseline eval sec', round(t1 - t0, 4))
print('rank', rec['rank'], 'pivots', rec['pivots'], 'bad', rec['hit_bad'], 'D', rec['D'])
print('R_phi', repr(rec['R_phi']), 'R2', repr(rec['R2']), 'R_J', repr(rec['R_J']), 'R_full', repr(rec['R_full']))
print('E_a', rec['E_a'], 'target', rec['target'], 'Z', rec['Z'])
Kref = [[int(x) for x in row] for row in rec['K']]
res['baseline_fast'] = {
    'K': Kref, 'pivots': rec['pivots'], 'rank': rec['rank'], 'hit_bad': rec['hit_bad'],
    'D': rec['D'], 'Z': rec['Z'], 'E_a': rec['E_a'], 'target': rec['target'],
    'C_full': rec['C_full'], 'R_phi': rec['R_phi'], 'R2': rec['R2'], 'R_J': rec['R_J'],
    'R_full': rec['R_full'], 'EC': rec['EC'], 'Ephi': rec['Ephi'],
}
res['baseline_fast']['min_Ci'] = float(min(rec['EC']))
# EC is E[C_i], not per-node C. compute exact per-node C min via lib66 path? do below.
res['baseline_fast']['expected'] = {
    'R_phi': 0.854436835857356, 'R2': 0.510422673847398, 'R_J': 0.3994639053409772,
    'R_full': -0.10642867614778817, 'D': 1617, 'E_a': 5.790955907966493,
    'target': 3.4100773858161424,
}

# ---- independent cross-check via lib66 (MITM D + scalar trie) ----
t0 = time.perf_counter()
D66 = lib66.signed_kernel_mitm(Kref, split=9, return_weights=True)
st66 = lib66.sequential_stats(D66, n=18)
t1 = time.perf_counter()
print('lib66 sec', round(t1 - t0, 2), 'D', len(D66))
res['lib66'] = {'D': len(D66), 'R_phi': st66['R_phi'], 'R2': st66['R2'], 'R_J': st66['R_J'],
                'R_full': st66['R_full'], 'E_a': st66['E_a'], 'target': st66['target'],
                'Z': st66['Z'], 'C_full': st66['C_full']}
res['diffs_fast_minus_lib66'] = {
    'R_phi': rec['R_phi'] - st66['R_phi'], 'R2': rec['R2'] - st66['R2'],
    'R_J': rec['R_J'] - st66['R_J'], 'R_full': rec['R_full'] - st66['R_full'],
    'E_a': rec['E_a'] - st66['E_a'], 'target': rec['target'] - st66['target'],
}

# compare D sets: convert lib66 signed tuples (-1,0,1) to (0,1,6)
D_fast, wt_fast = lib.buildD(np.array(Kref))
set_fast = set()
for row in D_fast:
    set_fast.add(tuple(int(6 if x == 6 else x) for x in row))
# convert 6->-1 representation: fast 6 means -1. Normalize to signed -1/0/1
set_fast = set(tuple(-1 if x == 6 else int(x) for x in row) for row in D_fast.tolist())
set_66 = set(tuple(int(x) for x in d) for d, w in D66)
res['D_set_equal'] = bool(set_fast == set_66)
res['D_sizes'] = [len(set_fast), len(set_66)]
# weight agreement
wt66 = {tuple(int(x) for x in d): sum(1 for x in d if x != 0) for d, w in D66}
res['weights_equal'] = bool(all(wt66[tuple(-1 if x == 6 else int(x) for x in row)] == int(w) for row, w in zip(D_fast.tolist(), wt_fast.tolist())))

# ---- timing benchmark components ----
Karr = np.array(Kref, dtype=np.int64)
timings = {}
for name, fn, reps in [
    ('rref', lambda: lib.rref_mod7(Karr), 200),
    ('hitting_bad', lambda: lib.hitting_bad(Karr), 20),
    ('buildD', lambda: lib.buildD(Karr), 40),
]:
    t0 = time.perf_counter()
    for _ in range(reps):
        fn()
    timings[name] = (time.perf_counter() - t0) / reps
D, wt = lib.buildD(Karr)
t0 = time.perf_counter()
for _ in range(100):
    lib.stats_from_D(D, wt)
timings['stats_from_D'] = (time.perf_counter() - t0) / 100
timings_total = sum(timings.values())
res['timings_sec_per_eval'] = {k: round(v, 5) for k, v in timings.items()}
res['timings_sec_per_eval']['total'] = round(timings_total, 5)
print('timings', res['timings_sec_per_eval'])
print('D_set_equal', res['D_set_equal'], 'weights_equal', res['weights_equal'])
print('diffs fast-lib66', res['diffs_fast_minus_lib66'])

# ---- check all per-node C in [1/3,1]? ----
# recompute per-node C list quickly from D rows
Df = D.astype(np.int64)
Df = np.where(Df == 6, -1, Df)
w = lib.U_POW[wt.astype(np.int64)]
r = w / w.sum()
prefix = np.zeros(len(D), dtype=np.int64)
minC = 1.0
cnt_lt = 0
for i in range(18):
    if i == 0:
        inv = np.zeros(len(D), dtype=np.int64); ng = 1
    else:
        uq, inv = np.unique(prefix, return_inverse=True); ng = len(uq)
    gm = np.bincount(inv, weights=r, minlength=ng)
    sym = np.bincount(inv * 7 + (Df[:, i] + 1).astype(np.int64), weights=r, minlength=ng * 7).reshape(ng, 7)
    C = np.sum(sym * sym, axis=1) / (gm * gm)
    minC = min(minC, float(C.min()))
    cnt_lt += int(np.sum(C < 1.0 / 3.0 - 1e-12))
    prefix = prefix * 7 + (Df[:, i] + 1)
res['min_per_node_C'] = minC
res['num_nodes_C_below_one_third'] = cnt_lt

with open(os.path.join(OUT, '01_baseline.json'), 'w') as f:
    json.dump(res, f, indent=1)
print('WROTE', os.path.join(OUT, '01_baseline.json'))
