#!/usr/bin/env python3
"""Mixed-difference identity for the split gain at fixed p (n = 3).

For a fixed distribution p and split k | rest, tilt the adjacency weight of block k to sigma1 and of the rest to sigma2
(w = 1 if equal, sigma if adjacent, 0 otherwise). With t = log sigma,
    F(t1, t2) = log m(p; t1, t2),   Sep(t1, t2) = log m(p_k; t1) + log m(p_rest; t2),   G = Sep - F  (log-gain).
Sep is separable, so d^2 G / dt1 dt2 = - Cov_{q_t}(a_k, a_rest), and integrating over (-inf, t]^2:
    G(t, t) = G(-inf, t) + G(t, -inf) - G(-inf, -inf) - I_k,    I_k = int int Cov_{q_t}(a_k, a_rest) dt1 dt2.
The script evaluates both sides (Gauss-Legendre in sigma on [0, s]^2) at the witness, p*, B, BLK and the below-line
pool points with the largest CC, to see whether I_k (integrated positive association) separates and what the boundary
terms do.  Usage: mixed_difference.py stats_s0600.json
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import A7, REST, W3_of, kkt, load_json, marg  # noqa: E402

D = load_json(sys.argv[1])
s, T = D['s'], D['T']
W = W3_of(s)
I7 = np.eye(7)


def blockW(k, s1, s2):
    mats = [I7 + (s1 if j == k else s2) * A7 for j in range(3)]
    return np.kron(np.kron(mats[0], mats[1]), mats[2])


def adjmat(k, which):
    ONE = np.ones((7, 7))
    if which == 'k':
        mats = [A7 if j == k else ONE for j in range(3)]
        return np.kron(np.kron(mats[0], mats[1]), mats[2])
    out = 0
    for l in REST[k]:
        mats = [A7 if j == l else ONE for j in range(3)]
        out = out + np.kron(np.kron(mats[0], mats[1]), mats[2])
    return out


AK = [adjmat(k, 'k') for k in range(3)]
AR = [adjmat(k, 'r') for k in range(3)]


def logm_fixed(p, k, s1, s2):
    S = np.flatnonzero(p > 0)
    return float(np.log(p[S] @ blockW(k, s1, s2)[np.ix_(S, S)] @ p[S]))


def sep(p, k, s1, s2):
    pk, pr = marg(p, (k,)), marg(p, REST[k])
    W1 = I7 + s1 * A7
    W2 = np.kron(I7 + s2 * A7, I7 + s2 * A7)
    return float(np.log(pk @ W1 @ pk) + np.log(pr @ W2 @ pr))


def cov(p, k, s1, s2):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Wt = blockW(k, s1, s2)[np.ix_(S, S)]
    Q = np.outer(ps, ps) * Wt
    Q /= Q.sum()
    a, b = AK[k][np.ix_(S, S)], AR[k][np.ix_(S, S)]
    return float((Q * a * b).sum() - (Q * a).sum() * (Q * b).sum())


xg, wg = np.polynomial.legendre.leggauss(48)
sig, wsig = s * (xg + 1) / 2, s * wg / 2           # nodes on (0, s)


def report(name, p):
    rows = []
    for k in range(3):
        G = lambda a, b: sep(p, k, a, b) - logm_fixed(p, k, a, b)
        lhs = G(s, s)
        b1, b2, b0 = G(0.0, s), G(s, 0.0), G(0.0, 0.0)
        Ik = sum(wsig[i] * wsig[j] * cov(p, k, sig[i], sig[j]) / (sig[i] * sig[j])
                 for i in range(len(sig)) for j in range(len(sig)))
        rows.append({'k': k, 'log_gain': lhs, 'G(0,s)': b1, 'G(s,0)': b2, 'G(0,0)': b0, 'I_k': Ik,
                     'identity_residual': lhs - (b1 + b2 - b0 - Ik), 'cov_at_s': cov(p, k, s, s)})
    print('%-22s m-T=%+.3e  per split: log-gain %s | I_k %s | boundary b1+b2-b0 %s | Cov_q(a_k,a_rest) %s | resid %.1e' % (
        name, p @ W @ p - T, ['%.4f' % r['log_gain'] for r in rows], ['%.4f' % r['I_k'] for r in rows],
        ['%.4f' % (r['G(0,s)'] + r['G(s,0)'] - r['G(0,0)']) for r in rows], ['%.4f' % r['cov_at_s'] for r in rows],
        max(abs(r['identity_residual']) for r in rows)), flush=True)
    return rows


if __name__ == '__main__':
    P = D['points']
    below = [p for p in P if p['m'] <= T * (1 + 1e-13)]
    named = {}
    for p in P:
        for t in p['tags']:
            if t in ('S62', 'S65', 'pstar', 'B', 'BLK_1|23'):
                named[t] = p
    out = {}
    for t in ('S62', 'S65', 'pstar', 'B', 'BLK_1|23'):
        if t in named:
            out[t] = report(t, kkt(W, named[t]['support_list'])[0])
    for j, p in enumerate(sorted(below, key=lambda p: -p['CC'])[:6]):
        out['below_topCC_%d' % j] = report('below-line, CC=%.3f' % p['CC'], kkt(W, p['support_list'])[0])
    (Path(__file__).resolve().parent / ('mixed_difference_s%04d.json' % round(1000 * s))).write_text(json.dumps(out, indent=1) + '\n')
