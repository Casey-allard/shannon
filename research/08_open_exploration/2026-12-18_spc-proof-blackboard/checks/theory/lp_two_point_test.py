#!/usr/bin/env python3
"""Theory seat: can Lemma A (m <= T  =>  X <= x*) come from two-point (Delsarte) information alone?

X = 2 sum_{i<j} Cov_q(a_i, a_j) and m depend on p only through its difference distribution
D(d) = sum_x p_x p_{x+d} on Z_7^3: with w(d) = prod_i w1(d_i), w1(0) = 1, w1(+-1) = s, else 0,
  m = sum_d D(d) w(d),  E_i m = sum_{d: d_i = +-1} D(d) w(d),  P(a_i = a_j = 1) m = sum_{d_i, d_j = +-1} D(d) w(d).
Delsarte relaxation: D >= 0, D(d) = D(-d), sum_d D = 1, Dhat(chi) = sum_d D(d) cos(2 pi <chi,d>/7) >= 0.
We impose m = m0 <= T and balanced E_i = e0/3, maximise the linear part 2 q2 + 6 q3, and report
X_LP(m0, e0) = max(2 q2 + 6 q3) - (2/3) e0^2 (the exact value of X at any balanced feasible D attaining the max).
If X_LP greatly exceeds the S_self floor (about 0.42 below T on known points), no two-point argument can give Lemma A.
Also reports the Delsarte lower bound on m_3(s) (min m over the relaxation) as a sanity check.
Usage: lp_two_point_test.py out.json [s]
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'lp_two_point_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
G = list(itertools.product(range(7), repeat=3))
N = len(G)
w1 = np.array([1, s, 0, 0, 0, 0, s])
adj1 = np.array([0, 1, 0, 0, 0, 0, 1])
w = np.array([w1[d[0]] * w1[d[1]] * w1[d[2]] for d in G])
ai = np.array([[adj1[d[c]] for c in range(3)] for d in G])          # (N, 3) conflict indicators of the difference d
k = ai.sum(1)
F = np.array([[np.cos(2 * np.pi * (c[0] * d[0] + c[1] * d[1] + c[2] * d[2]) / 7) for d in G] for c in G])
neg = np.array([G.index(tuple((-t) % 7 for t in d)) for d in G])


def m1_value():
    best = np.inf
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            idx = list(S_)
            z = np.linalg.solve(W1[np.ix_(idx, idx)], np.ones(r))
            if (z <= 0).any():
                continue
            p = np.zeros(7)
            p[idx] = z / z.sum()
            if (W1 @ p >= 1 / z.sum() - 1e-14).all():
                best = min(best, 1 / z.sum())
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
z2 = np.linalg.solve(W2[np.ix_(S20, S20)], np.ones(20))
T = m1_value() / z2.sum()
MSTAR = 0.0284379906884258                                        # p* (support 87), exact value in exact_identity_check

# equality rows: sum D = 1, D(d) = D(-d)
sym_rows = []
for i in range(N):
    j = neg[i]
    if i < j:
        r = np.zeros(N)
        r[i], r[j] = 1, -1
        sym_rows.append(r)
A_eq_base = np.vstack([np.ones(N)] + sym_rows)
b_eq_base = np.concatenate([[1.0], np.zeros(len(sym_rows))])
A_ub = -F                                                          # -Dhat <= 0
b_ub = np.zeros(N)

res_min = linprog(w, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_base, b_eq=b_eq_base, bounds=(0, None), method='highs')
lp_min_m = float(res_min.fun)
print('s=%.4f  T=%.10f  m*=%.10f  Delsarte lower bound on m_3: %.10f (ratio to m* %.5f)' % (s, T, MSTAR, lp_min_m, lp_min_m / MSTAR))

lin = (2 * (k == 2) + 6 * (k == 3)) * w                           # m0 * (2 q2 + 6 q3)
out = {'s': s, 'T': T, 'm_star': MSTAR, 'delsarte_min_m': lp_min_m, 'scan': []}
for m0 in (T, 0.997 * T, MSTAR):
    best = None
    for e0 in np.linspace(0.05, 1.5, 59):
        rows = [A_eq_base, w[None, :]] + [(ai[:, c] * w)[None, :] for c in range(3)]
        rhs = np.concatenate([b_eq_base, [m0], [m0 * e0 / 3] * 3])
        r = linprog(-lin, A_ub=A_ub, b_ub=b_ub, A_eq=np.vstack(rows), b_eq=rhs, bounds=(0, None), method='highs')
        if r.status != 0:
            continue
        D = r.x
        q = [float((w * D * (k == t)).sum() / m0) for t in range(4)]
        X = -r.fun / m0 - (2 / 3) * e0 ** 2
        rec = {'m0': m0, 'e0': float(e0), 'X': float(X), 'q': q, 'D0': float(D[0]), 'min_Dhat': float((F @ D).min())}
        out['scan'].append(rec)
        if best is None or X > best['X']:
            best = rec
    print('m0/T=%.5f: max over balanced Delsarte-feasible D of X = %.4f at E=%.3f, q(a=0..3)=%s, D(0)=%.4g'
          % (m0 / T, best['X'], best['e0'], ' '.join('%.3f' % t for t in best['q']), best['D0']))
    out['best_m0_%.5f' % (m0 / T)] = best
OUT.write_text(json.dumps(out, indent=1) + '\n')
