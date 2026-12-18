"""Seat T: own boundary-point (augmented-Lagrangian) solver for weighted theta; memory O(n^2).
primal: max <C,X>, tr X = 1, X_ij = 0 on edges, X psd (C = r r^T, r = sqrt(w/wmax)).
dual:   min y0, W = y0 I + Y_E - C psd.  UB from any Y_E: lambda_max(C - Y_E).
"""
import numpy as np


def theta_bpm(wts, A, maxit=20000, tol=1e-9, log=None, every=500):
    n = len(wts)
    wmax = max(wts)
    r = np.sqrt(np.array([x / wmax for x in wts], float))
    C = np.outer(r, r)
    E = np.triu(A, 1); E = E | E.T
    X = np.eye(n) / n
    Z = np.zeros((n, n))
    sigma = 1.0
    best_ub, best_Y, lb = np.inf, None, 0.0
    for it in range(1, maxit + 1):
        y0 = (np.trace(Z + C) + (np.trace(X) - 1.0) / sigma) / n
        Y = np.where(E, Z + C + X / sigma, 0.0)
        W = y0 * np.eye(n) + Y - C - X / sigma
        W = (W + W.T) / 2
        lam, V = np.linalg.eigh(W)
        pos = lam > 0
        Zn = (V[:, pos] * lam[pos]) @ V[:, pos].T
        Xn = sigma * ((V[:, ~pos] * (-lam[~pos])) @ V[:, ~pos].T)
        pres = abs(np.trace(Xn) - 1) + np.linalg.norm(Xn[E])
        dres = np.linalg.norm(Zn - Z) * sigma
        X, Z = Xn, Zn
        if it % 20 == 0:
            if pres > 3 * dres:
                sigma *= 0.8
            elif dres > 3 * pres:
                sigma *= 1.25
        if it % every == 0 or it == maxit:
            ub = np.linalg.eigvalsh(C - Y)[-1]
            if ub < best_ub:
                best_ub, best_Y = ub, Y.copy()
            Xs = np.where(E, 0.0, X); Xs = (Xs + Xs.T) / 2
            sh = max(0.0, -np.linalg.eigvalsh(Xs)[0]) * (1 + 1e-9)
            lb = max(lb, (np.sum(C * Xs) + sh * np.sum(r * r)) / (np.trace(Xs) + n * sh))
            if log:
                log(f"  it={it} sigma={sigma:.2e} ub={ub:.12f} lb={lb:.12f} gap={(best_ub-lb)/best_ub:.2e}")
            if (best_ub - lb) / best_ub < tol:
                break
    return best_ub * (1 + 1e-9) * wmax, lb * wmax, best_Y
