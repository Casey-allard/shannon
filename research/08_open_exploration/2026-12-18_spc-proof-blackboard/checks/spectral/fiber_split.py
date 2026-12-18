#!/usr/bin/env python3
"""Spectral seat: what the product bound m <= T = m1 m2 says about the conflict law, checked at the named points.

Exact identities used (n = 3, any p, any s):
  rho_J := q(x_J = y_J) = e_{-J} / m,  e_{-J} := p^T W^{(-J)} p = sum over fibres {x_J = const} of fibre energies,
  where W^{(-J)} is W with the coordinate factors in J replaced by the identity.  Hence mu_i = 1 - rho_i,
  Cov_q(a_i, a_j) = rho_ij - rho_i rho_j,  D = -sum_i mu_i^2 + 2 sum_{i<j} Cov_q(a_i, a_j).
  Each plane fibre has energy >= m2 (mass)^2 and each line fibre >= m1 (mass)^2, so for every p
      rho_i  >= m2 ||P_i||^2 / m        (F1),       rho_jk >= m1 ||P_jk||^2 / m      (F2),
  and if m <= T these become rho_i >= ||P_i||^2 / m1, rho_jk >= ||P_jk||^2 / m2.
  The product bound also gives m <= m(P_i) m(P_jk) (energy of the product of p's own marginals).
We report the slack factors e_{-i} / (m2 ||P_i||^2), e_{-jk} / (m1 ||P_jk||^2), the split ratio m / (m(P_i) m(P_jk)), the
cross-split covariance Cov_q(a_i, a_j + a_k), the support-graph components and where q(a = 3) sits by direction class.
Float64 (all quantities are explicit finite sums).  Usage: fiber_split.py spectral_profile.json out.json
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

prof = json.loads(Path(sys.argv[1]).read_text())
HERE = Path(__file__).resolve().parent
STATES = list(itertools.product(range(7), repeat=3))


def W1(s):
    M = np.eye(7)
    for i in range(7):
        M[i, (i + 1) % 7] = M[i, (i - 1) % 7] = s
    return M


def run(label, s, supports, m1, m2):
    w1 = W1(s)
    W = np.kron(np.kron(w1, w1), w1)
    W2 = np.kron(w1, w1)
    res = {}
    T = m1 * m2
    for name, S in supports.items():
        S = sorted(S)
        z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
        p = np.zeros(343)
        p[S] = z / z.sum()
        m = p @ W @ p
        P3 = p.reshape(7, 7, 7)
        out = {'m_minus_T': m - T}
        # agreement probabilities via fibre energies
        rho = {}
        for J in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]:
            fac = [np.eye(7) if i in J else w1 for i in range(3)]
            WJ = np.kron(np.kron(fac[0], fac[1]), fac[2])
            rho[J] = (p @ WJ @ p) / m
        mu = [1 - rho[(i,)] for i in range(3)]
        cov = {(i, j): rho[(i, j)] - rho[(i,)] * rho[(j,)] for i, j in [(0, 1), (0, 2), (1, 2)]}
        D = -sum(v * v for v in mu) + 2 * sum(cov.values())
        out['D_from_rho'] = D
        out['q_a3_from_rho'] = 1 - sum(rho[(i,)] for i in range(3)) + sum(rho[J] for J in [(0, 1), (0, 2), (1, 2)]) - rho[(0, 1, 2)]
        splits = []
        for i in range(3):
            j, k = [a for a in range(3) if a != i]
            Pi = P3.sum(axis=tuple(a for a in range(3) if a != i))
            Pjk = P3.sum(axis=i).reshape(49)
            mPi, mPjk = Pi @ w1 @ Pi, Pjk @ W2 @ Pjk
            e_i, e_jk = rho[(i,)] * m, rho[(j, k)] * m
            splits.append({'split': '%d|%d%d' % (i + 1, j + 1, k + 1), 'm/(m(P_i)m(P_jk))': m / (mPi * mPjk),
                           'm(P_i)/m1': mPi / m1, 'm(P_jk)/m2': mPjk / m2,
                           'F1_slack e_-i/(m2|P_i|^2)': e_i / (m2 * (Pi @ Pi)), 'F2_slack e_-jk/(m1|P_jk|^2)': e_jk / (m1 * (Pjk @ Pjk)),
                           'F1_rhs_if_below ||P_i||^2/m1': (Pi @ Pi) / m1, 'rho_i': rho[(i,)],
                           'F2_rhs_if_below ||P_jk||^2/m2': (Pjk @ Pjk) / m2, 'rho_jk': rho[(j, k)],
                           'Cov_q(a_i, a_j + a_k)': cov[tuple(sorted((i, j)))] + cov[tuple(sorted((i, k)))]})
        out['splits'] = splits
        # support graph components and direction classes of triple-adjacent pairs
        Sset = set(S)
        adj = {x: [] for x in S}
        dirq = {}
        for x in S:
            for d in itertools.product((-1, 0, 1), repeat=3):
                if d == (0, 0, 0):
                    continue
                y = tuple((a + b) % 7 for a, b in zip(STATES[x], d))
                yi = 49 * y[0] + 7 * y[1] + y[2]
                if yi in Sset:
                    adj[x].append(yi)
                    if all(d):
                        key = ''.join('+' if v * d[0] > 0 else '-' for v in d)
                        dirq[key] = dirq.get(key, 0) + p[x] * p[yi] * s ** 3 / m
        seen, comps = set(), []
        for x in S:
            if x in seen:
                continue
            stack, comp = [x], []
            seen.add(x)
            while stack:
                v = stack.pop()
                comp.append(v)
                for w in adj[v]:
                    if w not in seen:
                        seen.add(w)
                        stack.append(w)
            comps.append(len(comp))
        out['components'] = sorted(comps, reverse=True)
        out['q_a3_by_direction'] = dirq
        res[name] = out
    return {'s': s, 'm1': m1, 'm2': m2, 'T': T, 'points': res}


if __name__ == '__main__':
    out = {}
    for label, s in (('3/5', 0.6), ('123/200', 0.615)):
        import importlib.util
        spec = importlib.util.spec_from_file_location('sp', HERE / 'spectral_profile.py')
        sp = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sp)
        pts, _ = sp.load_points(label)
        prod, m1, m2 = sp.product_point(sp.Fr(label))
        pts = dict(product_p1xp2=sorted(prod), **pts)
        out[label] = run(label, s, pts, float(m1), float(m2))
        for name, r in out[label]['points'].items():
            sp_ = r['splits']
            print('%-7s %-14s m-T %+.2e comps %-12s q3dir %s | ratio m/(mPi mPjk) %s | F1 slack %s | F2 slack %s | crossCov %s'
                  % (label, name, r['m_minus_T'], str(r['components'][:4]), {k: round(v, 3) for k, v in sorted(r['q_a3_by_direction'].items())},
                     ' '.join('%.4f' % t['m/(m(P_i)m(P_jk))'] for t in sp_), ' '.join('%.3f' % t['F1_slack e_-i/(m2|P_i|^2)'] for t in sp_),
                     ' '.join('%.3f' % t['F2_slack e_-jk/(m1|P_jk|^2)'] for t in sp_), ' '.join('%.4f' % t['Cov_q(a_i, a_j + a_k)'] for t in sp_)))
            assert abs(r['D_from_rho'] - prof[label]['points'][name]['D']) < 1e-10
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1, default=float) + '\n')
