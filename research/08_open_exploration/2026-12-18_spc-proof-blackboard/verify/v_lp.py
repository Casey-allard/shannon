#!/usr/bin/env python3
"""spectral-8 and theory-5: the translation-invariant DNN / Delsarte LP for m_3(s), own formulation.

Variables D(d) >= 0 on Z7^3 with D(d) = D(-d), sum D = 1, Fourier transform >= 0 (D = autocorrelation of p, or
its translation average of X = p p^T).  m = sum_d D(d) w(d).  The q-law of the conflict pattern is
D(d) w(d) / m, so q(a=3) >= c is the linear constraint sum_{a(d)=3} D w >= c sum D w.
(1) v(c) = min m subject to q(a=3) >= c, for c in a grid; find where v(c) = T.
(2) theory-5: max X = 2 sum_{i<j} Cov_q(a_i, a_j) subject to m = level and balanced E_i = E/3 (X linear then), over
    a grid of E; levels T and m* (p*).
Solved with HiGHS through scipy.optimize.linprog, and the (1) values re-solved with a second solver (CLARABEL via cvxpy).
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
s = 0.6
T = 4436224 / 154985611
mstar = 2218112 / 77998197
ds = list(itertools.product(range(7), repeat=3))
N = len(ds)
idx = {d: i for i, d in enumerate(ds)}


def rel(c):
    c %= 7
    return 0 if c == 0 else (1 if c in (1, 6) else None)


w = np.zeros(N)
a = np.zeros(N, dtype=int)
ai = np.zeros((3, N))
for i, d in enumerate(ds):
    r = [rel(c) for c in d]
    if None in r:
        continue
    w[i] = s ** sum(r)
    a[i] = sum(r)
    for k in range(3):
        ai[k, i] = r[k]
# symmetric variables: one per orbit {d, -d}
reps = []
rep_of = {}
for d in ds:
    nd = tuple((-c) % 7 for c in d)
    key = min(d, nd)
    if key not in rep_of:
        rep_of[key] = len(reps)
        reps.append(key)
nv = len(reps)
E = np.zeros((N, nv))            # D = E @ y
for d in ds:
    nd = tuple((-c) % 7 for c in d)
    E[idx[d], rep_of[min(d, nd)]] = 1.0
F = np.array([[np.cos(2 * np.pi * np.dot(k, d) / 7) for d in ds] for k in ds])   # real transform (D symmetric)
Fy = F @ E
ones = np.ones(N) @ E
wy = w @ E
w3 = (w * (a == 3)) @ E


def v_of_c(c):
    A_ub = np.vstack([-Fy, -(w3 - c * wy)[None, :]])
    b_ub = np.zeros(A_ub.shape[0])
    res = linprog(wy, A_ub=A_ub, b_ub=b_ub, A_eq=ones[None, :], b_eq=[1.0], bounds=[(0, None)] * nv, method='highs')
    assert res.status == 0, res.message
    return res.fun


out = {'v_of_c': {}}
for c in (0.0, 0.06, 0.07, 0.10, 0.15, 0.20, 0.21, 0.22, 0.30):
    v = v_of_c(c)
    out['v_of_c'][c] = v
    print('v(%.2f) = %.10f  (T = %.10f, v/T - 1 = %+.4f)' % (c, v, T, v / T - 1), flush=True)
lo, hi = 0.15, 0.30
for _ in range(40):
    mid = (lo + hi) / 2
    if v_of_c(mid) < T:
        lo = mid
    else:
        hi = mid
print('v(c) reaches T at c = %.4f' % hi)
out['c_at_T'] = hi

# second solver for v(0) and v(0.06)
try:
    import cvxpy as cp
    y = cp.Variable(nv, nonneg=True)
    for c in (0.0, 0.06):
        prob = cp.Problem(cp.Minimize(wy @ y), [Fy @ y >= 0, (w3 - c * wy) @ y >= 0, ones @ y == 1])
        prob.solve(solver=cp.CLARABEL)
        out['v_of_c_clarabel_%.2f' % c] = prob.value
        print('CLARABEL v(%.2f) = %.10f' % (c, prob.value))
except Exception as e:  # noqa: BLE001
    print('cvxpy check failed:', e)

# (2) theory-5: max X at fixed m and balanced E_i
wa = [(w * ai[k]) @ E for k in range(3)]
waa = [((w * ai[i] * ai[j]) @ E) for i in range(3) for j in range(i + 1, 3)]
best = {}
for lvl_name, lvl in (('T', T), ('m*', mstar)):
    rows = []
    for Ev in np.arange(0.30, 1.51, 0.05):
        # constraints: sum D w = lvl ; sum D w a_k = lvl * Ev/3 (k = 0,1,2) ; sum D = 1 ; F D >= 0
        A_eq = np.vstack([ones, wy] + [wa[k] for k in range(3)])
        b_eq = [1.0, lvl] + [lvl * Ev / 3] * 3
        cobj = -sum(waa) / lvl                      # maximise sum_{i<j} E_q[a_i a_j]
        res = linprog(cobj, A_ub=-Fy, b_ub=np.zeros(N), A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * nv, method='highs')
        if res.status != 0:
            continue
        Sij = -res.fun
        X = 2 * Sij - 2 * 3 * (Ev / 3) ** 2
        yv = res.x
        q3 = (w3 @ yv) / lvl
        rows.append((float(Ev), float(X), float(q3)))
    bx = max(rows, key=lambda r: r[1])
    best[lvl_name] = {'max_X': bx[1], 'at_E': bx[0], 'q_a3': bx[2], 'grid': rows}
    print('level %s: max X = %.4f at E = %.2f with q(a=3) = %.3f' % (lvl_name, bx[1], bx[0], bx[2]), flush=True)
out['theory5'] = best
(HERE / 'v_lp.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
