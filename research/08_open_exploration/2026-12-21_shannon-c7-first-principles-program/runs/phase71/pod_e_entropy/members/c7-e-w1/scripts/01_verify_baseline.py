#!/usr/bin/env python3
"""Phase71 w1 baseline confirmation: pinned n18 D2069 record, fast + independent lib66."""
import importlib.util
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
BASE = os.path.join(OUT, 'baseline_best_known.json')


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load('n18_lib', os.path.join(HERE, 'n18_lib.py'))
P66 = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
lib66 = load('lib_eval66', P66)

with open(BASE) as f:
    bk = json.load(f)
K = np.array(bk['K'], dtype=np.int64)
res = {'input': BASE, 'pinned_expected': {
    'rank': 6, 'hit_bad': 0, 'hit_total': 117648, 'D': 2069,
    'R_phi': 0.8201487036600299,
}}

# Fast exact evaluation.
t0 = time.perf_counter()
rec = lib.evaluate(K)
ft = time.perf_counter() - t0
assert rec is not None
res['fast'] = {
    'rank': rec['rank'], 'pivots': list(rec['pivots']), 'hit_bad': rec['hit_bad'],
    'hit_total': 7 ** 6 - 1, 'D': rec['D'], 'R_phi': rec['R_phi'], 'R2': rec['R2'],
    'R_J': rec['R_J'], 'R_full': rec['R_full'], 'E_a': rec['E_a'],
    'target': rec['target'], 'Z': rec['Z'], 'C_full': rec['C_full'],
    'K': [[int(x) for x in row] for row in rec['K']],
    'min_Ci': float(min(rec['EC'])), 'seconds': ft,
}

# Independent lib66: independent RREF, brute hitting, signed MITM D, scalar trie.
t0 = time.perf_counter()
rr66 = lib66.rref_mod7(K.tolist())
rank66 = lib66.rank_mod7(K.tolist())
bad66 = lib66.hitting_bad_brute(K.tolist())
D66 = lib66.signed_kernel_mitm(K.tolist(), split=9, return_weights=True)
st66 = lib66.sequential_stats(D66, n=18)
it = time.perf_counter() - t0
res['lib66'] = {
    'rank': int(rank66), 'pivots': [int(x) for x in rr66[1]],
    'hit_bad': int(bad66), 'D': len(D66), 'R_phi': st66['R_phi'], 'R2': st66['R2'],
    'R_J': st66['R_J'], 'R_full': st66['R_full'], 'E_a': st66['E_a'],
    'target': st66['target'], 'Z': st66['Z'], 'C_full': st66['C_full'],
    'seconds': it,
}

# RREF equality and D multiset equality (fast uses 0,1,6 -> signed 0,1,-1).
Df, wtf = lib.buildD(rec['K'])
sf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
s66 = set(tuple(int(x) for x in d) for d, w in D66)
res['rref_equal'] = bool(np.array_equal(np.array(rr66[0], dtype=np.int64), rec['K']))
res['D_set_equal'] = bool(sf == s66)
res['D_sizes'] = [len(sf), len(s66)]
wt66 = {tuple(int(x) for x in d): int(sum(1 for x in d if x != 0)) for d, w in D66}
res['weights_equal'] = bool(all(wt66[tuple(-1 if x == 6 else int(x) for x in row)] == int(w)
                               for row, w in zip(Df.tolist(), wtf.tolist())))
res['fast_minus_lib66'] = {
    k: float(res['fast'][k] - res['lib66'][k])
    for k in ('R_phi', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full')
}

# Confirm exact pinned values / validity.
res['checks'] = {
    'rank6': res['fast']['rank'] == 6 and res['lib66']['rank'] == 6,
    'bad0_of_117648': res['fast']['hit_bad'] == 0 and res['lib66']['hit_bad'] == 0,
    'D2069': res['fast']['D'] == 2069 and res['lib66']['D'] == 2069,
    'D_set_equal': res['D_set_equal'], 'weights_equal': res['weights_equal'],
    'rref_equal': res['rref_equal'],
    'matches_pinned_Rphi_1e-12': abs(res['fast']['R_phi'] - 0.8201487036600299) < 1e-12,
}
assert all(res['checks'].values()), res['checks']
with open(os.path.join(OUT, '01_baseline.json'), 'w') as f:
    json.dump(res, f, indent=1)
print('BASELINE OK rank6 bad0/117648 D2069 Rphi', repr(res['fast']['R_phi']),
      'lib66', repr(res['lib66']['R_phi']), 'diff', res['fast_minus_lib66']['R_phi'])
print('timings fast %.4fs lib66 %.4fs, checks' % (ft, it), res['checks'])
