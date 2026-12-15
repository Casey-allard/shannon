"""Seat T: memory-light weighted Lovasz theta via smoothed lambda_max minimisation (own implementation).
theta_w(G) = min_{Y sym, supp(Y) in E} lambda_max(r r^T - Y),  r = sqrt(w / wmax).
f_mu(Y) = mu * log sum_i exp(lambda_i / mu) >= lambda_max; minimise with L-BFGS for decreasing mu.
UB = lambda_max(r r^T - Y) at the final Y (float eigvalsh + 1e-9 relative safety margin: NUMERICAL-certified).
LB = value of a primal X built from the softmax eigen-weights, edge entries zeroed, psd-repaired by a shift.
"""
import numpy as np
from scipy.optimize import minimize


def theta_smooth(wts, A, mus=(1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5), iters=3000, log=print, Y0=None):
    n = len(wts)
    wmax = max(wts)
    r = np.sqrt(np.array([x / wmax for x in wts], float))
    C = np.outer(r, r)
    iu = np.argwhere(np.triu(A, 1))
    I, J = iu[:, 0], iu[:, 1]
    y = np.zeros(len(iu)) if Y0 is None else Y0

    def mat(y):
        M = C.copy()
        M[I, J] -= y; M[J, I] -= y
        return M

    def f(y, mu):
        lam, V = np.linalg.eigh(mat(y))
        z = (lam - lam[-1]) / mu
        e = np.exp(z); s = e.sum()
        val = lam[-1] + mu * np.log(s)
        p = e / s
        G = (V * p) @ V.T                      # d f / d M
        g = -2.0 * G[I, J]                     # M_IJ = C - y on both triangles
        return val, g, p, V
    best = (np.inf, y)
    for mu in mus:
        res = minimize(lambda yy: f(yy, mu)[:2], y, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=iters, maxcor=30, gtol=1e-12, ftol=1e-15))
        y = res.x
        lmax = np.linalg.eigvalsh(mat(y))[-1]
        if lmax < best[0]:
            best = (lmax, y.copy())
        log(f"  mu={mu:.0e} nit={res.nit} f={res.fun:.12f} lmax={lmax:.12f}")
    lmax, y = best
    ub = lmax * (1 + 1e-9) + 1e-12
    # primal lower bound
    val, g, p, V = f(y, mus[-1])
    X = (V * p) @ V.T
    X[I, J] = 0; X[J, I] = 0
    lm = np.linalg.eigvalsh(X)[0]
    sh = max(0.0, -lm) * (1 + 1e-9)
    lb = (np.sum(C * X) + sh * np.sum(r * r)) / (np.trace(X) + n * sh)
    return ub * wmax, lb * wmax, y
