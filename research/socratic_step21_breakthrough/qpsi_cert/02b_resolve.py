#!/usr/bin/env python3
"""Resolve the three status-4 cells with solver variants + Farkas/slack probes."""
import numpy as np, math, json, sys
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask
import highspy

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CACHE = {}

def data(d):
    if d in CACHE: return CACHE[d]
    ex = build_K(d, exact=True)
    ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0 * math.cos(2.0 * math.pi / 7.0)
    K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
    phi = K / N[:, None]
    i0 = ty.index(tuple([d] + [0] * 3))
    em = edge_mask(ty)
    wt = np.array([sum(t[1:]) for t in ty])
    CACHE[d] = (ty, phi, i0, em, wt)
    return CACHE[d]

def matrices(d, T, colscale=False):
    ty, phi, i0, em, wt = data(d)
    n = len(ty)
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    P = phi.copy()
    obj = np.ones(n)
    if colscale:
        s = np.sqrt((phi ** 2).sum(axis=0)); s[s == 0] = 1.0
        P = phi / s[None, :]; obj = np.ones(n) / s
    return ty, P, i0, em, Drows, Orows, obj

def call_scipy(d, T, method='highs', colscale=False, opts=None):
    ty, P, i0, em, Drows, Orows, obj = matrices(d, T, colscale)
    n = len(ty)
    A_ub = -P[Drows]; b_ub = np.zeros(len(Drows))
    A_eq = np.vstack([np.eye(n)[i0][None, :], P[Orows]])
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    res = linprog(-obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method=method, options=opts or {})
    return res

def call_highs_direct(d, T, colscale=False, presolve=True, solver='simplex'):
    ty, P, i0, em, Drows, Orows, obj = matrices(d, T, colscale)
    n = len(ty)
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('threads', 1)
    h.setOptionValue('presolve', 'on' if presolve else 'off')
    h.setOptionValue('solver', solver)
    h.addVars(n, np.zeros(n), np.array([0.0 if em[i] else highspy.kHighsInf for i in range(n)]))
    # objective maximize sum obj*a : Highs max? use changeObjectiveSense or negate
    h.changeColsCost(n, np.arange(n, dtype=np.int32), -obj)
    # rows: Delsarte: P[Drows] a >= 0 -> lower 0, upper inf ; OA: P[Orows] a = 0 ; anchor = 1
    rows = []; rlo=[]; rhi=[]
    for m in Drows:
        rows.append(P[m]); rlo.append(0.0); rhi.append(highspy.kHighsInf)
    for m in Orows:
        rows.append(P[m]); rlo.append(0.0); rhi.append(0.0)
    e = np.zeros(n); e[i0]=1.0; rows.append(e); rlo.append(1.0); rhi.append(1.0)
    A = np.array(rows)
    starts = np.arange(len(rows)+1, dtype=np.int32) * n
    idx = np.tile(np.arange(n, dtype=np.int32), len(rows))
    h.addRows(len(rows), np.array(rlo), np.array(rhi), A.size, starts, idx, A.ravel())
    h.run()
    st = h.getModelStatus()
    val = h.getObjectiveValue() if st == highspy.HighsModelStatus.kOptimal else None
    return h, st, val, ty, P, i0, em, Drows, Orows, obj

def feas_to_json(st):
    return str(st)

if __name__ == '__main__':
    for d, T in [(11, 7), (12, 8), (12, 9)]:
        print('=== d', d, 'T', T, flush=True)
        for method in ['highs', 'highs-ds', 'highs-ipm']:
            r = call_scipy(d, T, method=method)
            print(' scipy', method, 'status', r.status, 'fun', r.fun, r.message[:70], flush=True)
        for cs in [False, True]:
            r = call_scipy(d, T, method='highs', colscale=cs)
            print(' colscale', cs, 'status', r.status, 'fun', r.fun, flush=True)
        for ps in [False, True]:
            h, st, val, ty, P, i0, em, Drows, Orows, obj = call_highs_direct(d, T, presolve=ps)
            print(' highs presolve', ps, 'status', st, 'val', val, flush=True)
            if st != highspy.HighsModelStatus.kOptimal:
                print('   dualray exists', h.getDualRayExist(), 'primalray', h.getPrimalRayExist(), flush=True)
