#!/usr/bin/env python3
"""Round-2 PO-2 lead: q_t on C7^3 at t=4/7 with tensor-structured multistart + KKT polish."""
from __future__ import annotations
import sys, os, time, math
from fractions import Fraction
import numpy as np

SHARED = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..", "round1", "pod2_vrana", "shared"))
sys.path.insert(0, SHARED)
import graphlib as gl


def proj_simplex_batch(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


T = 4.0 / 7.0
B = np.eye(7) + gl.cycle(7).astype(float)


def apply_M(P, d, t=T):
    out = P
    for ax in range(d):
        out = np.moveaxis(np.tensordot(B, out, axes=([1], [ax])), 0, ax)
    return (1 - t) * P + t * out


def q_min_power(d, t=T, n_starts=128, iters=4000, seed=0, extra=None):
    n = 7 ** d
    rng = np.random.default_rng(seed)
    shape = (7,) * d + (-1,)
    cols = [np.ones(n) / n]
    if extra is not None:
        for e in extra:
            cols.append(np.asarray(e, float) / np.sum(e))
    while len(cols) < n_starts:
        # mixture of Dirichlet and sparse subset starts
        if rng.random() < 0.5:
            cols.append(rng.dirichlet(np.ones(n)))
        else:
            k = int(rng.integers(5, min(n, 80) + 1))
            v = np.zeros(n); idx = rng.choice(n, size=k, replace=False); v[idx] = 1.0 / k
            cols.append(v)
    X = np.stack(cols[:n_starts], axis=-1).reshape(shape)
    L = float(t * 3 ** d + (1 - t)) + 1e-9
    prev = None
    for it in range(iters):
        G = apply_M(X, d, t)
        Xn = proj_simplex_batch((X - G / L).reshape(n, -1)).reshape(shape)
        if it % 100 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn; break
            prev = X.copy()
        X = Xn
    G = apply_M(X, d, t)
    vals = np.einsum("ij,ij->j", X.reshape(n, -1), G.reshape(n, -1))
    order = np.argsort(vals)
    Xf = X.reshape(n, -1)
    results = []
    for idx in order[:5]:
        results.append((float(vals[idx]), Xf[:, idx].copy()))
    return results


def kkt_polish(A, x, t=T, thresh=1e-6):
    S = np.nonzero(x > thresh)[0]
    if len(S) == 0:
        return None
    Ms = np.eye(len(S)) + t * A[np.ix_(S, S)].astype(float)
    try:
        y = np.linalg.solve(Ms, np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    if y.min() <= 0:
        return None
    V = float(y.sum())
    return dict(size=len(S), V=V, q=1.0 / V, ymin=float(y.min()), S=S, y=y)


if __name__ == "__main__":
    # build C7^3 adjacency via N tensor
    N7 = np.eye(7) + gl.cycle(7).astype(float)
    A3 = np.kron(np.kron(N7, N7), N7) - np.eye(343)
    q1 = 61.0 / 201.0
    print("q(C7)=", q1, "q(C7)^3=", q1 ** 3, "phi(C7)^3=", (201 / 61) ** 3)
    # extra starts: product minimizer on C7
    x1 = np.zeros(7)
    for i, v in zip([0, 2, 3, 4, 5], [61, 49, 21, 21, 49]):
        x1[i] = v / 201.0
    prod3 = np.kron(np.kron(x1, x1), x1)
    t0 = time.time()
    res = q_min_power(3, T, n_starts=96, iters=4000, seed=7, extra=[prod3])
    print("time", time.time() - t0)
    for val, x in res:
        print("raw q=", val, "phi=", 1 / val, "support", int((x > 1e-6).sum()))
        pol = kkt_polish(A3, x)
        if pol:
            print("  polish size", pol["size"], "q=", pol["q"], "phi=", pol["V"], "ymin", pol["ymin"],
                  "frac_q", Fraction(pol["q"]).limit_denominator(10 ** 8),
                  "frac_phi", Fraction(pol["V"]).limit_denominator(10 ** 8))
    # check product state value
    print("product-state q:", float(prod3 @ ((np.eye(343) * (3 / 7) + (4 / 7) * (np.kron(np.kron(N7, N7), N7))) @ prod3)))
