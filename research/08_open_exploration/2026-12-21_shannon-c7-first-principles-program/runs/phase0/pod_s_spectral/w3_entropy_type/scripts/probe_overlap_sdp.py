#!/usr/bin/env python3
"""Probe: max-min density-matrix overlap (entangled test-state) bound on C5 type classes."""
import itertools
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

# ---------- orthonormal representation family for C5 (nonedges orthogonal) ----------
def rep(theta, phi, s=1.0):
    ct, st = np.cos(theta), np.sin(theta)
    cf, sf = np.cos(phi), np.sin(phi)
    u0 = np.array([1., 0, 0])
    u1 = np.array([ct, st, 0.])
    u2 = np.array([0., cf, sf])
    u3 = np.array([0., 0., 1.])
    cr = np.array([st * sf, -ct * sf, ct * cf])
    cr /= np.linalg.norm(cr)
    return np.stack([u0, u1, u2, u3, s * cr])


def lambda_for_rep(U, P, nrep=50):
    def f(v):
        al, be = v
        c = np.array([np.sin(al) * np.cos(be), np.sin(al) * np.sin(be), np.cos(al)])
        ov = U @ c
        if np.min(np.abs(ov)) < 1e-15:
            return 1e9
        return -2 * np.sum(P * np.log(np.abs(ov)))
    best = None
    rng = np.random.default_rng(12345)
    for _ in range(nrep):
        v = rng.uniform([0.05, -np.pi], [np.pi - 0.05, np.pi])
        r = minimize(f, v, method='Nelder-Mead', options={'xatol': 1e-13, 'fatol': 1e-13, 'maxiter': 10000})
        if best is None or r.fun < best:
            best = r.fun
    return best


def lambda_marton(P):
    """Marton lambda via optimizing over the full 2-param rep family + handle (4 vars)."""
    def f(v):
        th, ph, al, be = v
        c = np.array([np.sin(al) * np.cos(be), np.sin(al) * np.sin(be), np.cos(al)])
        U = rep(th, ph)
        ov = U @ c
        if np.min(np.abs(ov)) < 1e-15:
            return 1e9
        return -2 * np.sum(P * np.log(np.abs(ov)))
    best = None
    rng = np.random.default_rng(7)
    for _ in range(30):
        v = rng.uniform([0.05, 0.05, 0.2, -np.pi], [np.pi - 0.05, np.pi - 0.05, np.pi - 0.2, np.pi])
        r = minimize(f, v, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-12, 'maxiter': 20000})
        rr = minimize(f, r.x, method='BFGS', options={'gtol': 1e-12, 'maxiter': 20000})
        val = min(r.fun, rr.fun)
        if best is None or val < best:
            best = val
    return best


def type_words(P, n):
    """all words with exact symbol counts n*P (P must be rational denominator dividing n)."""
    counts = []
    for p in P:
        c = p * n
        if abs(c - round(c)) > 1e-9:
            raise ValueError(f'nP not integral: {c}')
        counts.append(int(round(c)))
    words = []
    # generate all sequences with given counts
    def rec(prefix, rem):
        if sum(rem) == 0:
            words.append(tuple(prefix))
            return
        for sym in range(len(rem)):
            if rem[sym] > 0:
                rem[sym] -= 1
                rec(prefix + [sym], rem)
                rem[sym] += 1
    rec([], counts)
    return words


def overlap_bound(U, words, n, solver=cp.CLARABEL):
    """max t s.t. rho>=0, tr rho=1, v_x^T rho v_x >= t; returns t and B=-log(t)/n."""
    # v_x tensor products
    vecs = []
    for w in words:
        v = U[w[0]]
        for s in w[1:]:
            v = np.kron(v, U[s])
        vecs.append(v)
    D = len(vecs[0])
    rho = cp.Variable((D, D), symmetric=True)
    t = cp.Variable()
    cons = [rho >> 0, cp.trace(rho) == 1]
    for v in vecs:
        cons.append(cp.quad_form(v, rho) >= t)  # v^T rho v
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver=solver, verbose=False)
    return prob.value, -np.log(max(prob.value, 1e-300)) / n, prob.status


if __name__ == '__main__':
    Uunif = rep(0.9045568953362846, 2.475353218620457)
    print('uniform rep overlaps', (Uunif @ np.array([-0.66874031, -0.32491969, 0.6687403])) ** 2)
    for name, P in [('adj pair (0,1)', np.array([1, 1, 0, 0, 0]) / 2),
                    ('nonadj pair (0,2)', np.array([1, 0, 1, 0, 0]) / 2),
                    ('single 0', np.array([1, 0, 0, 0, 0.])),
                    ('1/3,1/3,1/3', np.array([1, 1, 1, 0, 0]) / 3),
                    ('1/2,1/4,1/4', np.array([2, 1, 1, 0, 0]) / 4)]:
        n = int(round(1 / np.min(P[P > 0]))) if all(abs(P[i] * 0 + 0) < 1 for i in range(5)) else 1
        # infer common denominator
        from fractions import Fraction
        fr = [Fraction(float(p)).limit_denominator(50) for p in P]
        n = 1
        for f in fr:
            n = n * f.denominator // np.gcd(n, f.denominator)
        print('\n===', name, 'P', P, 'denom n', n)
        try:
            words = type_words(P, n)
        except Exception as e:
            print('  skip', e)
            continue
        lamP = lambda_marton(P)
        print('  |T_P^n|=', len(words), 'lambda(P) approx', lamP)
        if n <= 3:
            t, B, status = overlap_bound(Uunif, words, n)
            print('  tau SDP', t, 'status', status, 'B_n', B, 'gap lambda-B', lamP - B,
                  'prod baseline', np.exp(-n * lamP))
