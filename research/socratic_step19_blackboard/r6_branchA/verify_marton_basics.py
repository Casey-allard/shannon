"""Sanity checks for the block-Marton law ingredients (independent small code):
(1) weighted theta multiplicativity under strong product with product weights;
(2) Lambda(G,q) via TH form  ==  inf_w [log theta(G,w) - sum q log w]  (convex duality)."""
import math, warnings
import numpy as np, cvxpy as cp, scipy.optimize as so


def cyc(n):
    A = np.zeros((n, n), int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def wtheta(A, w):
    N = len(w)
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[0, v + 1] == Y[v + 1, v + 1] for v in range(N)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(N) for j in range(i + 1, N) if A[i, j]]
    x = cp.hstack([Y[v + 1, v + 1] for v in range(N)])
    p = cp.Problem(cp.Maximize(w @ x), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); p.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return p.value


def lam_th(A, q):
    N = len(q)
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1] + [Y[0, v + 1] == Y[v + 1, v + 1] for v in range(N)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(N) for j in range(i + 1, N) if A[i, j]]
    x = cp.hstack([Y[v + 1, v + 1] for v in range(N)])
    p = cp.Problem(cp.Maximize(q @ cp.log(x)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); p.solve(solver="CLARABEL")
    return -np.sum(q * np.log(q)) + p.value


def lam_inf(A, q):
    f = lambda s: math.log(wtheta(A, np.exp(s))) - q @ s
    r = so.minimize(f, np.zeros(len(q)), method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-7, fatol=1e-11))
    return r.fun


rng = np.random.default_rng(11)
A5, A7 = cyc(5), cyc(7)
S = np.kron(A5 + np.eye(5, dtype=int), A5 + np.eye(5, dtype=int)) - np.eye(25, dtype=int)
for _ in range(3):
    w1, w2 = rng.uniform(0.2, 2, 5), rng.uniform(0.2, 2, 5)
    print("theta_w(C5xC5, w1(x)w2) = %.9f ; product = %.9f" % (wtheta(S, np.kron(w1, w2)), wtheta(A5, w1) * wtheta(A5, w2)))
for _ in range(2):
    q = rng.dirichlet(np.ones(7) * 5)
    print("Lambda(C7,q): TH form %.7f ; inf_w form %.7f" % (lam_th(A7, q), lam_inf(A7, q)))
