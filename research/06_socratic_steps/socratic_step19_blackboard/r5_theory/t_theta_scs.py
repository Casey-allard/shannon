"""Seat T: weighted theta via SCS on the dual SDP  min t s.t. t I - C + Y_E psd  (memory-light).
UB = lambda_max(C - Y_E) recomputed in float64 (+ relative 1e-9 margin).  LB from the PSD-constraint
dual X (edge entries zeroed, psd-repaired by a shift).  Own implementation (cvxpy front end)."""
import numpy as np


def theta_scs(wts, A, eps=1e-8, max_iters=200000):
    import cvxpy as cp
    import scipy.sparse as sp
    n = len(wts)
    wmax = max(wts)
    r = np.sqrt(np.array([x / wmax for x in wts], float))
    C = np.outer(r, r)
    iu = np.argwhere(np.triu(A, 1))
    rows = np.concatenate([iu[:, 0] * n + iu[:, 1], iu[:, 1] * n + iu[:, 0]])
    cols = np.concatenate([np.arange(len(iu)), np.arange(len(iu))])
    Em = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, len(iu)))
    y = cp.Variable(len(iu)); t = cp.Variable()
    S = t * np.eye(n) - C + cp.reshape(Em @ y, (n, n), order="C")
    con = S >> 0
    p = cp.Problem(cp.Minimize(t), [con])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)    # any Y gives a valid UB; inaccuracy only loosens it
        p.solve(solver=cp.SCS, eps_abs=eps, eps_rel=eps, max_iters=max_iters)
    Y = np.zeros((n, n)); Y[iu[:, 0], iu[:, 1]] = y.value; Y[iu[:, 1], iu[:, 0]] = y.value
    ub = np.linalg.eigvalsh(C - Y)[-1] * (1 + 1e-9)
    X = np.asarray(con.dual_value); X = (X + X.T) / 2
    X[iu[:, 0], iu[:, 1]] = 0; X[iu[:, 1], iu[:, 0]] = 0
    sh = max(0.0, -np.linalg.eigvalsh(X)[0]) * (1 + 1e-9)
    lb = (np.sum(C * X) + sh * np.sum(r * r)) / (np.trace(X) + n * sh)
    return ub * wmax, lb * wmax
