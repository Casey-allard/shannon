#!/usr/bin/env python3
import sys, os, json, itertools, math, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n21_lib as L
import orderlib as OL

K21 = np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)
K6 = np.array([[1,0,3,4,6,2],[0,1,0,3,2,0]], dtype=np.int64)

t0=time.time()
rr = L.rref_mod7(K21)
print('K21 rref same?', np.array_equal(rr[0], K21), rr[1])
D21, wt21 = L.buildD(K21)
print('D21', D21.shape, 'wt range', wt21.min(), wt21.max(), 'time', time.time()-t0)
# D6 brute
D6 = []
for v in itertools.product((0,1,6), repeat=6):
    if np.all(K6 @ np.array(v) % 7 == 0):
        D6.append(v)
D6 = np.array(D6, dtype=np.int16)
wt6 = (D6 != 0).sum(axis=1).astype(np.int64)
print('D6', D6.shape, wt6.tolist())

om21 = OL.OrderModel(D21, wt21)
om6 = OL.OrderModel(D6, wt6)
res21 = om21.rphi_levels(range(21))
res6 = om6.rphi_levels(range(6))
print('n21 baseline', {k: res21[k] for k in ('R_phi','R2','R_J','R_full')})
print('n21 phi levels', np.array2string(res21['phi'], precision=8))
print('n21 EC', np.array2string(res21['EC'], precision=6))
print('n6 baseline', {k: res6[k] for k in ('R_phi','R2','R_J','R_full')})
print('n6 phi levels', res6['phi'])
print('target21', om21.target, 'target6', om6.target, 'sum', om21.target+om6.target)
print('Ea21', om21.Ea, 'Ea6', om6.Ea, 'Z21', om21.Z, 'Z6', om6.Z)
print('additive Rphi', res21['R_phi']+res6['R_phi'])

# exhaustive n6 orders
best6 = []
for p in itertools.permutations(range(6)):
    r = om6.rphi(p)
    best6.append((r, p))
best6.sort()
print('n6 best 5:')
for r,p in best6[:5]:
    print(' ', repr(r), p)
print('n6 worst', best6[-1][0], best6[-1][1])
n_tie = sum(1 for r,p in best6 if abs(r - best6[0][0]) < 1e-13)
print('n6 # within 1e-13 of best:', n_tie)

# product model
D27, wt27 = OL.product_D(D21, wt21, D6, wt6)
print('D27', D27.shape, 'wt range', wt27.min(), wt27.max())
om27 = OL.OrderModel(D27, wt27)
res27 = om27.rphi_levels(range(27))
print('n27 baseline', {k: res27[k] for k in ('R_phi','R2','R_J','R_full')})
print('n27 phi levels', np.array2string(res27['phi'], precision=8))
print('additive Rphi max diff', res27['R_phi'] - (res21['R_phi']+res6['R_phi']))
print('additive R2 max diff', res27['R2'] - (res21['R2']+res6['R2']))
print('target27', om27.target, 'sum targets', om21.target+om6.target)
# interleaved order: evens from n21 then n6? construct alternating
inter = []
i = j = 0
while len(inter) < 27:
    if i < 21:
        inter.append(i); i += 1
    if j < 6:
        inter.append(21 + j); j += 1
print('inter order', inter)
rinter = om27.rphi_levels(inter)
print('inter Rphi', rinter['R_phi'], 'diff vs additive', rinter['R_phi']-(res21['R_phi']+res6['R_phi']))
print('inter R2', rinter['R2'], 'diff vs additive', rinter['R2']-(res21['R2']+res6['R2']))
print('inter RJ', rinter['R_J'], 'baseline RJ', res27['R_J'], 'Rfull', rinter['R_full'])
print('D27 Z', om27.Z, 'Z21*Z6', om21.Z*om6.Z)
