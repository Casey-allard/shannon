#!/usr/bin/env python3
"""Weighted Lovasz theta of the 7-letter confusability graph L' + gradient (opus-lb-architect).
theta(L', w) = min_{A} lambda_max(A), A_ii = w_i, A_ij = sqrt(w_i w_j) for non-adjacent (SEP) pairs,
A_ij free for confusable (non-sep) pairs.  Any A gives a rigorous upper bound on Theta(blowup)."""
import itertools, math
import numpy as np
from scipy.optimize import minimize
from letter_codes import LET, sep

EDGES = [(i, j) for i, j in itertools.combinations(range(7), 2) if not sep(LET[i], LET[j])]

def theta_w(w, x0=None, iters=3):
    wv = np.array([float(w[l]) for l in LET])
    s = np.sqrt(wv)
    base = np.outer(s, s)
    def build(z):
        A = base.copy()
        for k, (i, j) in enumerate(EDGES):
            A[i, j] = A[j, i] = z[k]
        return A
    scale = wv.sum()
    base = base / scale
    def fs(z, beta):
        lam, V = np.linalg.eigh(build(z))
        m = lam.max()
        e = np.exp(beta * (lam - m)); p = e / e.sum()
        val = m + np.log(e.sum()) / beta
        g = np.array([2 * np.sum(p * V[i, :] * V[j, :]) for (i, j) in EDGES])
        return val, g
    z = np.zeros(len(EDGES)) if x0 is None else x0 / scale
    for beta in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
        r = minimize(fs, z, args=(beta,), jac=True, method='L-BFGS-B',
                     options={'maxiter': 5000, 'gtol': 1e-13, 'ftol': 1e-16})
        z = r.x
    lam = np.linalg.eigvalsh(build(z))[-1]
    return lam * scale, z * scale

def theta_grad(w, h=1e-6):
    t0, z = theta_w(w)
    g = {}
    for l in LET:
        dh = h * sum(w.values())
        w2 = dict(w); w2[l] = w[l] + dh
        t1, _ = theta_w(w2, x0=z, iters=1)
        g[l] = (t1 - t0) / dh
    return t0, g

if __name__ == '__main__':
    from letter_codes import W_BASER5
    t, z = theta_w(W_BASER5)
    print("theta_w(baseR5) =", t, " rate1 ceiling", t ** 0.2)
    t, g = theta_grad(W_BASER5)
    print("grad", {l: round(v, 5) for l, v in g.items()}, "Euler check", sum(g[l] * W_BASER5[l] for l in LET))
