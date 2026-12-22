#!/usr/bin/env python3
"""Exploration 2: feasibility counts for n12 K12 to pin in baseline_data_12."""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L
import hit_lib as H

K = np.array([
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
], dtype=np.int64)
r, n = K.shape
hit = H.scan_hitting(K, chunk=200000, collect=True)
cc, cv, cj = hit["crit_coeff"], hit["crit_val"], hit["crit_col"]
bycol = {j: (cc[cj == j], cv[cj == j]) for j in range(n)}
COEFF = L.coefficient_vectors(r).astype(np.int64)
V0 = (COEFF @ K) % 7
B0 = (V0 == 3) | (V0 == 4)
H0 = B0.sum(axis=1).astype(np.int64)


def all_vecs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for t in range(m - 1, -1, -1):
        out[:, t] = z % 7
        z //= 7
    return out


allv = {d: all_vecs(d) for d in range(1, 5)}
allv[0] = all_vecs(0)
feas = {}
for j in range(n):
    E, c = bycol[j]
    B, piv = L.rref_gf7(E)
    rj = len(piv)
    U = E[:, piv]
    Y = allv[rj]
    vals = (Y @ U.T) % 7
    bval = np.where(c == 3, 1, 6)
    yok = np.all((vals == 0) | (vals == bval[None, :]), axis=1)
    cnt = int(yok.sum())
    formula = cnt * 7 ** (r - rj)
    feas[j] = formula
    print("col %2d m=%2d r_j=%d |Y|=%s feasible_v=%d frac=%.4g" %
          (j, len(c), rj, cnt, formula, formula / 7 ** r))


def brute_bad_col_batch(j, vmat):
    add = (COEFF @ vmat.T) % 7
    outside = (H0 - B0[:, j].astype(np.int64))[:, None]
    nh = ((V0[:, j][:, None] + add) % 7)
    nh = (nh == 3) | (nh == 4)
    return (outside + nh.astype(np.int64) == 0).sum(axis=0).astype(int)


single_by_col = {}
sfeas = []
for j in range(n):
    dv = []; labs = []
    for i in range(r):
        for t in range(1, 7):
            v = np.zeros(r, dtype=np.int64); v[i] = t
            dv.append(v); labs.append((i, t))
    Vmat = np.array(dv, dtype=np.int64)
    actual = brute_bad_col_batch(j, Vmat)
    E, c = bycol[j]
    nv = (c[None, :] + Vmat @ E.T) % 7
    pred = (~((nv == 3) | (nv == 4))).sum(axis=1).astype(int)
    assert np.array_equal(actual, pred)
    single_by_col[j] = int(np.sum(pred == 0))
    for q, (i, t) in enumerate(labs):
        if pred[q] == 0:
            sfeas.append((i, j, t))
print("single feasible total", len(sfeas), "by col", single_by_col)
print("single feasible list", sfeas)

sh = []
shear_by_col = {}
for j in range(n):
    E, c = bycol[j]
    wk = (E @ K) % 7
    vlist = []; labs = []
    for k in range(n):
        for a in range(1, 7):
            vlist.append((a * K[:, k]) % 7); labs.append((k, a))
    Vmat = np.array(vlist, dtype=np.int64)
    actual = brute_bad_col_batch(j, Vmat)
    pred = []
    for k, a in labs:
        nv = (c + a * wk[:, k]) % 7
        pred.append(int(np.sum(~((nv == 3) | (nv == 4)))))
    pred = np.array(pred)
    assert np.array_equal(actual, pred)
    shear_by_col[j] = int(np.sum(pred == 0))
    for q, (k, a) in enumerate(labs):
        if pred[q] == 0:
            sh.append((j, k, a))
print("shear feasible total", len(sh), "by col", shear_by_col)
from collections import Counter
print("shear diag", Counter((j, a) for j, k, a in sh if j == k))
print("shear offdiag count", sum(1 for j, k, a in sh if j != k))
print("shear feasible list", sh)
print("non-sign scalings bad per col (lambda=2..5):")
for s in [2, 3, 4, 5]:
    print(s, [len(bycol[j][1]) for j in range(n)])
