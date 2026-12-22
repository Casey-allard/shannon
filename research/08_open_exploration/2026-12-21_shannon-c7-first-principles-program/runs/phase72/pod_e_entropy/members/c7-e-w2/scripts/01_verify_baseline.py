#!/usr/bin/env python3
"""Phase72 w2 baseline confirmation: pinned n24 D22759 record, fast + independent lib66.

Pinned: rank8 pivots [0,1,2,3,5,9,18,19], hitting bad 0/5764800, D 22759,
R_phi 1.1169961080014525, R2 0.6929631464546269.
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
os.makedirs(OUT, exist_ok=True)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from baseline_payload import K24, R_PHI_PINNED


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load('n24_lib', os.path.join(HERE, 'n24_lib.py'))
P66 = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'phase66', 'pod_e_entropy',
                                     'members', 'c7-e-w2', 'scripts', 'lib_eval.py'))
lib66 = load('lib_eval66', P66)
R_PHI_PINNED_R2 = 0.6929631464546269

K = np.array(K24, dtype=np.int64) % 7
# write baseline best_known for workers
with open(os.path.join(OUT, 'baseline_best_known.json'), 'w') as f:
    json.dump({'K': [[int(x) for x in row] for row in K], 'R_phi': R_PHI_PINNED,
               'D': 22759, 'rank': 8}, f, indent=1)

res = {'input': 'baseline_payload.K24 (phase70 w1 products n24_new)',
       'pinned_expected': {'rank': 8, 'pivots': [0, 1, 2, 3, 5, 9, 18, 19],
                           'hit_bad': 0, 'hit_total': 5764800, 'D': 22759,
                           'R_phi': R_PHI_PINNED, 'R2': R_PHI_PINNED_R2}}

# ---- Fast exact evaluation ----
t0 = time.perf_counter()
rec = lib.evaluate(K)
ft = time.perf_counter() - t0
assert rec is not None
res['fast'] = {
    'rank': rec['rank'], 'pivots': list(rec['pivots']), 'hit_bad': rec['hit_bad'],
    'hit_total': 7 ** 8 - 1, 'D': rec['D'], 'R_phi': rec['R_phi'], 'R2': rec['R2'],
    'R_J': rec['R_J'], 'R_full': rec['R_full'], 'E_a': rec['E_a'],
    'target': rec['target'], 'Z': rec['Z'], 'C_full': rec['C_full'],
    'HminusL': rec['HminusL'],
    'K': [[int(x) for x in row] for row in rec['K']],
    'min_Ci': float(min(rec['EC'])), 'max_Ci': float(max(rec['EC'])),
    'seconds': ft,
}
assert np.array_equal(rec['K'], K), 'pinned rows are not canonical RREF'
assert rec['hit_bad'] == 0 and rec['D'] == 22759

# hitting via full enumeration cross-check (fast, 7^8-1 vectorized chunks)
t0 = time.perf_counter()
bad_full = lib.hitting_bad_full(rec['K'])
res['hitting_bad_full_enum'] = bad_full
res['seconds_hitting_full_enum'] = time.perf_counter() - t0
assert bad_full == 0

# ---- Independent lib66: RREF, brute hitting, signed MITM D, scalar trie ----
t0 = time.perf_counter()
rr66 = lib66.rref_mod7(K.tolist())
rank66 = lib66.rank_mod7(K.tolist())
bad66 = lib66.hitting_bad_brute(K.tolist())
t_hit66 = time.perf_counter() - t0
print('lib66 rref/hitting done %.3fs bad=%d' % (t_hit66, bad66), flush=True)

t0 = time.perf_counter()
D66 = lib66.signed_kernel_mitm(K.tolist(), split=12, return_weights=True)
t_D66 = time.perf_counter() - t0
print('lib66 signed MITM D done %.3fs |D|=%d' % (t_D66, len(D66)), flush=True)

t0 = time.perf_counter()
st66 = lib66.sequential_stats(D66, n=24)
t_stats66 = time.perf_counter() - t0
it = time.perf_counter() - t0
res['lib66'] = {
    'rank': int(rank66), 'pivots': [int(x) for x in rr66[1]],
    'hit_bad': int(bad66), 'D': len(D66), 'R_phi': st66['R_phi'], 'R2': st66['R2'],
    'R_J': st66['R_J'], 'R_full': st66['R_full'], 'E_a': st66['E_a'],
    'target': st66['target'], 'Z': st66['Z'], 'C_full': st66['C_full'],
    'HminusL': st66['HminusL'],
}
res['rref_equal'] = bool(np.array_equal(np.array(rr66[0], dtype=np.int64), rec['K']))

# D set / weight equality
Df, wtf = lib.buildD(rec['K'])
sf = set(tuple(-1 if x == 6 else int(x) for x in row) for row in Df.tolist())
s66 = set(tuple(int(x) for x in d) for d, w in D66)
res['D_set_equal'] = bool(sf == s66)
res['D_sizes'] = [len(sf), len(s66)]
wt66 = {tuple(int(x) for x in d): int(sum(1 for x in d if x != 0)) for d, w in D66}
res['weights_equal'] = bool(all(wt66[tuple(-1 if x == 6 else int(x) for x in row)] == int(w)
                               for row, w in zip(Df.tolist(), wtf.tolist())))
res['fast_minus_lib66'] = {
    k: float(res['fast'][k] - res['lib66'][k])
    for k in ('R_phi', 'R2', 'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full', 'HminusL')
}

# exact active-coordinate structure of the baseline
res['active_cols_natural'] = [int(i) for i, c in enumerate(rec['EC']) if c < 1.0 - 1e-15]
res['EC'] = [float(x) for x in rec['EC']]

res['checks'] = {
    'rank8': res['fast']['rank'] == 8 and res['lib66']['rank'] == 8,
    'pivots_pinned': res['fast']['pivots'] == [0, 1, 2, 3, 5, 9, 18, 19],
    'bad0_of_5764800': res['fast']['hit_bad'] == 0 and res['lib66']['hit_bad'] == 0,
    'D22759': res['fast']['D'] == 22759 and res['lib66']['D'] == 22759,
    'D_set_equal': res['D_set_equal'], 'weights_equal': res['weights_equal'],
    'rref_equal': res['rref_equal'],
    'matches_pinned_Rphi_1e-11': abs(res['fast']['R_phi'] - R_PHI_PINNED) < 1e-11,
    'matches_pinned_R2_1e-11': abs(res['fast']['R2'] - R_PHI_PINNED_R2) < 1e-11,
    'fast_matches_lib66_Rphi_1e-11': abs(res['fast_minus_lib66']['R_phi']) < 1e-11,
    'fast_matches_lib66_R2_1e-11': abs(res['fast_minus_lib66']['R2']) < 1e-11,
}
res['timings'] = {'fast_total': ft, 'lib66_hitting': t_hit66, 'lib66_D': t_D66,
                  'lib66_stats': t_stats66}
assert all(res['checks'].values()), res['checks']
with open(os.path.join(OUT, '01_baseline.json'), 'w') as f:
    json.dump(res, f, indent=1)
print('BASELINE OK rank8 bad0/5764800 D22759 Rphi', repr(res['fast']['R_phi']),
      'lib66', repr(res['lib66']['R_phi']), 'diff', res['fast_minus_lib66']['R_phi'])
print('R2 fast', repr(res['fast']['R2']), 'diff', res['fast_minus_lib66']['R2'])
print('active_cols_natural', res['active_cols_natural'])
print('timings', res['timings'])
