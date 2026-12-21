#!/usr/bin/env python3
"""Phase 7: search non-uniform global minimizers on u1 face ker R_n cap Delta.

For n=2,3: construct real Fourier basis of ker R_n (frequencies = 0 or with at
least one coordinate in {3,4}); sample the simplex intersection by alternating
projections; evaluate H, nDelta, I_q, R and test R>=1/16 / entropy floor.
Also verifies the n=3 hyperplane uniform minimizer ratio .093411091947.
"""
import itertools
import json
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U1)


def indices(n):
    return list(itertools.product(range(P), repeat=n))


def build_W(n):
    V = indices(n)
    N = len(V)
    W = np.zeros((N, N))
    Aexp = np.zeros((N, N), dtype=int)
    for i, x in enumerate(V):
        for j, y in enumerate(V):
            dif = tuple((y[k] - x[k]) % P for k in range(n))
            if all(d in (0, 1, P - 1) for d in dif):
                a = sum(1 for d in dif if d in (1, P - 1))
                Aexp[i, j] = a
                W[i, j] = U1 ** a
    return V, W, Aexp


def fourier_basis(n):
    V = indices(n)
    N = len(V)
    # frequency set A = {0} union {k: some coordinate in {3,4}}
    Atup = []
    for k in itertools.product(range(P), repeat=n):
        if all(z == 0 for z in k) or any(z in (3, 4) for z in k):
            Atup.append(k)
    # build real basis from conjugate pairs
    seen = set()
    cols = [np.ones(N) / N]  # constant coefficient gives sum 1
    for k in Atup:
        if all(z == 0 for z in k):
            continue
        neg = tuple((-z) % P for z in k)
        if k in seen or neg in seen:
            continue
        seen.add(k); seen.add(neg)
        vals = np.array([np.exp(2j * np.pi * sum(k[i] * x[i] for i in range(n)) / P) for x in V])
        cols.append((2.0 / N) * vals.real)
        cols.append((2.0 / N) * vals.imag)
    B = np.array(cols).T  # N x dim, first column constant
    # orthonormalize nonconstant part
    Q, R = np.linalg.qr(B[:, 1:])
    # remove any dependent columns (numerical); use SVD
    U, S, Vt = np.linalg.svd(B[:, 1:], full_matrices=False)
    U = U[:, S > 1e-8]
    return B, U


def evaluate(p, W, Aexp, n):
    N = len(p)
    nz = p[p > 1e-15]
    H = float(-np.sum(nz * np.log(nz)))
    m = float(p @ W @ p)
    # use theoretical m=theta^-n; verify
    q = (p[:, None] * p[None, :] * W) / m
    Eqa = float(np.sum(q * Aexp))
    nDelta = H + math.log(m)
    Iq = Eqa * math.log(U1) - math.log(m)
    R = nDelta / Iq if abs(Iq) > 1e-14 else None
    return dict(H=H, m=m, m_theory=THETA ** (-n), Eqa=Eqa,
                nDelta=nDelta, Iq=Iq, R=R, min_p=float(p.min()),
                support=int(np.sum(p > 1e-14)))


def project_simplex(v):
    # Euclidean projection onto simplex
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    rho = np.nonzero(u * np.arange(1, len(v) + 1) > (css - 1))[0][-1]
    theta = (css[rho] - 1) / (rho + 1.0)
    return np.maximum(v - theta, 0)


def sample_face(n, nsamples=100, seed=0):
    V, W, Aexp = build_W(n)
    N = len(V)
    const = np.ones(N) / N
    U = fourier_basis(n)[1]  # N x (dim-1) orthonormal, zero-sum
    rng = np.random.default_rng(seed)
    out = []
    bestR = 1e9
    bestH = 1e9
    for s in range(nsamples):
        # random small perturbation around uniform (guaranteed nonnegative)
        if s % 3 == 0:
            c = rng.normal(size=U.shape[1])
            c /= np.linalg.norm(c)
            direction = U @ c
            minv = -const / np.where(direction < 0, direction, -1e9)
            alpha = rng.uniform(0.0, 0.95 * min(minv[direction < 0]) if np.any(direction < 0) else 1.0)
            p = const + alpha * direction
        else:
            # alternating projections from random simplex point
            x = rng.dirichlet(np.ones(N))
            for _ in range(300):
                # project onto affine kernel: remove component outside span U
                x = const + U @ (U.T @ (x - const))
                x = project_simplex(x)
            p = x
        if p.min() < -1e-10:
            continue
        ev = evaluate(p, W, Aexp, n)
        out.append(ev)
        if ev['R'] is not None and ev['R'] < bestR:
            bestR = ev['R']; bestH = ev['H'] / n
    # hyperplane test n=3
    return out, bestR, bestH


def main():
    out = {'u1': U1, 'theta': THETA, 'constant_from_rate_bound': ((2/3)*math.log(7)-math.log(THETA))/math.log(THETA)}
    for n in [2, 3]:
        t0 = __import__('time').time()
        evals, bestR, bestHn = sample_face(n, nsamples=60 if n == 2 else 40, seed=123 + n)
        Rvals = [e['R'] for e in evals if e['R'] is not None]
        Hn = [e['H'] / n for e in evals]
        out[str(n)] = dict(n=n, nsamples=len(evals), min_R=float(min(Rvals)) if Rvals else None,
                           max_R=float(max(Rvals)) if Rvals else None,
                           min_H_over_n=float(min(Hn)) if Hn else None,
                           entropy_floor_17over16=float((17.0 / 16.0) * math.log(THETA)),
                           min_R_all_gt_1over16=bool(min(Rvals) > 1.0 / 16.0) if Rvals else None,
                           best_R_sample=float(bestR) if bestR < 1e9 else None,
                           seconds=round(__import__('time').time() - t0, 2))
        print('n', n, out[str(n)], flush=True)
    # verify known n=3 hyperplane p_H: H={x0+2x1+3x2=0}
    V, W, Aexp = build_W(3)
    p = np.zeros(343)
    for i, x in enumerate(V):
        if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0:
            p[i] = 1.0 / 49.0
    ev = evaluate(p, W, Aexp, 3)
    out['hyperplane_n3'] = ev
    print('hyperplane n3', ev, flush=True)
    with open(os.path.join(OUT, '02_face_search.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
