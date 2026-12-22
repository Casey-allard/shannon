#!/usr/bin/env python3
"""Verify fast93 factor-aware F1/F2 evaluators against direct full-D trie."""
import json, time, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27_lib91 as L
import mix91 as M
import fast93 as F

OUT = HERE.parent / 'outputs'
rng = np.random.default_rng(930000)
B = M.BaseMaps()
base_full = B.eval_F1(np.zeros((3,18), dtype=np.int64))
base_fast = F.eval_F1_fast(np.zeros((3,18), dtype=np.int64))
checks = []
def chk(name, a, b, tol=1e-9):
    d = abs(a-b)
    ok = d <= tol
    checks.append(dict(name=name, ok=bool(ok), diff=float(d), a=float(a), b=float(b)))
    print(('PASS' if ok else 'FAIL'), name, 'diff', d, 'a', repr(a), 'b', repr(b), flush=True)

print('baseline full', base_full['R_phi'], 'fast', base_fast['R_phi'], flush=True)
chk('F1 baseline Rphi', base_full['R_phi'], base_fast['R_phi'])
chk('F1 baseline R2', base_full['R2'], base_fast['R2'])
chk('F1 baseline R_J', base_full['R_J'], base_fast['R_J'])
chk('F1 baseline R_full', base_full['R_full'], base_fast['R_full'])
chk('F1 baseline Ea', base_full['Ea'], base_fast['Ea'])
chk('F1 baseline Z', base_full['Z'], base_fast['Z'])

# random coordinate orders: test F1 W=0, and random W, against full direct
for trial in range(5):
    oA = list(rng.permutation(18)); oB = list(rng.permutation(9))
    order27 = oA + [18+j for j in oB]
    if trial == 0:
        W = np.zeros((3,18), dtype=np.int64)
    elif trial == 1:
        W = np.zeros((3,18), dtype=np.int64); W[:, 5] = [2,3,4]
    else:
        W = rng.integers(0, 7, size=(3,18))
    t0=time.time()
    ff = F.eval_F1_fast(W, oA, oB)
    t1=time.time()
    # direct full D
    keys = B.keys_F1(W)
    D, wt = B.D_F1_keys(keys)
    r = L.stats_D(D, wt, n=27, order=order27)
    t2=time.time()
    chk(f'F1 trial{trial} Rphi', r['R_phi'], ff['R_phi'])
    chk(f'F1 trial{trial} R2', r['R2'], ff['R2'])
    chk(f'F1 trial{trial} R_J', r['R_J'], ff['R_J'])
    chk(f'F1 trial{trial} R_full', r['R_full'], ff['R_full'])
    chk(f'F1 trial{trial} D_size', float(r['D_size']), float(ff['D_size']))
    print(f'  trial{trial} fast {t1-t0:.4f}s full {t2-t1:.4f}s', flush=True)

# F2 tests
for trial in range(4):
    oA = list(rng.permutation(18)); oB = list(rng.permutation(9))
    order27 = [18+j for j in oB] + oA
    if trial == 0:
        Um = np.zeros((6,9), dtype=np.int64)
    elif trial == 1:
        Um = np.zeros((6,9), dtype=np.int64); Um[:, 2] = [1,2,3,4,5,6]
    elif trial == 2:
        Um = rng.integers(0, 7, size=(6,9))
    else:
        Um = np.zeros((6,9), dtype=np.int64); Um[0,0]=1; Um[1,4]=3
    t0=time.time()
    ff = F.eval_F2_fast(Um, oA, oB)
    t1=time.time()
    r, D, wt = B.eval_F2(Um, order=order27)
    t2=time.time()
    chk(f'F2 trial{trial} Rphi', r['R_phi'], ff['R_phi'])
    chk(f'F2 trial{trial} R2', r['R2'], ff['R2'])
    chk(f'F2 trial{trial} R_J', r['R_J'], ff['R_J'])
    chk(f'F2 trial{trial} R_full', r['R_full'], ff['R_full'])
    chk(f'F2 trial{trial} D_size', float(r['D_size']), float(ff['D_size']))
    print(f'  trial{trial} fast {t1-t0:.4f}s full {t2-t1:.4f}s', flush=True)

# benchmark
W = rng.integers(0,7,size=(3,18)); Um = rng.integers(0,7,size=(6,9))
t0=time.time()
for _ in range(100):
    F.eval_F1_fast(rng.integers(0,7,size=(3,18)))
t1=time.time()
print('F1 factor eval avg', (t1-t0)/100, 's', flush=True)
# F1 with warm cache per order recompute each call new W
O = F.get_order(None,None)
t0=time.time()
for _ in range(100):
    F.eval_F1_fast(rng.integers(0,7,size=(3,18)))
t1=time.time()
print('F1 factor eval avg2', (t1-t0)/100, 's', flush=True)

out=dict(checks=checks, all_pass=all(c['ok'] for c in checks),
         baseline17=base_full, baseline_fast=base_fast,
         f1_avg=(t1-t0)/100 if False else None)
json.dump(out, open(OUT/'01_fast_verify93.json','w'), indent=1, default=float)
print('ALL_PASS', out['all_pass'], len(checks), flush=True)
