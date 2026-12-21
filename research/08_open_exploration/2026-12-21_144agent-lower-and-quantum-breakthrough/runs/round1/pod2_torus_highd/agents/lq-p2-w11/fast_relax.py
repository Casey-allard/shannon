#!/usr/bin/env python3
"""Fast direct-max subgradient soft-cube relaxation for d=7."""
from __future__ import annotations
import numpy as np
from scipy.spatial import cKDTree
L = 3.5

def eg(X, target=1.005, r=None):
    M, d = X.shape
    if r is None:
        r = target + 1e-9
    tree = cKDTree(X, boxsize=L)
    pairs = tree.query_pairs(r, p=np.inf, output_type="ndarray")
    grad = np.zeros_like(X)
    if pairs.shape[0] == 0:
        return 0.0, grad, {"npairs": 0, "minsep": L/2, "conf": 0}
    i = pairs[:, 0]; j = pairs[:, 1]
    diff = X[i] - X[j]
    diff -= L * np.round(diff / L)
    cyc = np.abs(diff)
    am = cyc.argmax(axis=1)
    s = cyc[np.arange(len(i)), am]
    deficit = target - s
    active = deficit > 0
    nconf = int((s < 1.0).sum())
    minsep = float(s.min())
    E = float((deficit[active] ** 2).sum())
    a = np.nonzero(active)[0]
    if a.size:
        coef = -2.0 * deficit[a] * np.sign(diff[a, am[a]])
        ii = i[a]; jj = j[a]; cc = am[a]
        for k in range(d):
            mask = cc == k
            if mask.any():
                grad[:, k] += np.bincount(ii[mask], weights=coef[mask], minlength=M)
                grad[:, k] -= np.bincount(jj[mask], weights=coef[mask], minlength=M)
    return E, grad, {"npairs": int(len(i)), "minsep": minsep, "conf": nconf}
