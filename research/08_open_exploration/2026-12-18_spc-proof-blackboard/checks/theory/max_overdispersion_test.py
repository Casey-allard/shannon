#!/usr/bin/env python3
"""Theory seat: is the KKT property essential for capping the over-dispersion below the product line?

Maximise D_o(p) = L - E^2 (L = s^2 p'W''p / p'Wp, E = s p'W'p / p'Wp) over ALL p in the simplex with p'Wp <= T
(no KKT condition), by SLSQP from several starts (p*, below-T strict local minimisers, the C1 < 0 witness).
If the maximum exceeds the R-floor of known below-T strict local minimisers (0.351 at s = 0.6), an energy-only
argument (e.g. the Lagrangian bound of lagrangian_test.py, even with exact global values) cannot prove the cap,
so any proof of the two-point half must use the KKT / local-minimality structure.  Float64; numerical only.
Usage: max_overdispersion_test.py out.json [s]
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'max_overdispersion_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
HERE = Path(__file__).resolve().parent
SPC = HERE.parents[2] / '2026-12-18_subproduct-c1-conjecture' / 'checks'
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)
ONES = np.ones((7, 7))
AA = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3)) * (W > 0)
W1d = W * AA                 # s W'
W2d = W * AA * (AA - 1)      # s^2 W''


def kkt(S, Wm, N=343, maxit=400):
    S = set(S)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(Wm[np.ix_(idx, idx)], np.ones(len(idx)))
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = Wm @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m
    return None


def m1_value():
    best = np.inf
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            r_ = kkt(S_, W1, 7)
            if r_ is not None:
                best = min(best, r_[1])
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
T = m1_value() * kkt(S20, W2, 49)[1]


def f_and_grad(p):
    Wp, Ap, Bp = W @ p, W1d @ p, W2d @ p
    m, e1, e2 = p @ Wp, p @ Ap, p @ Bp
    E, L = e1 / m, e2 / m
    gE = 2 * (Ap * m - e1 * Wp) / m ** 2
    gL = 2 * (Bp * m - e2 * Wp) / m ** 2
    return L - E * E, gL - 2 * E * gE


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
starts = {'pstar': kkt(S87, W)[0], 'witness': kkt(S62, W)[0]}
if abs(s - 0.6) < 1e-12:
    for k_, e in enumerate(json.loads((SPC / 'spc2_out.json').read_text())['sub'][:6]):
        starts['subT_end_%02d' % k_] = kkt(e['end_support'], W)[0]
res = {'s': s, 'T': T, 'runs': []}
cons = [{'type': 'eq', 'fun': lambda p: p.sum() - 1, 'jac': lambda p: np.ones_like(p)},
        {'type': 'ineq', 'fun': lambda p: 1 - (p @ W @ p) / T, 'jac': lambda p: -2 * (W @ p) / T}]
for name, p0 in starts.items():
    p0 = 0.98 * p0 + 0.02 / 343                                       # interior start
    r = minimize(lambda p: tuple(-v for v in f_and_grad(p)), p0, jac=True, method='SLSQP', bounds=[(0, 1)] * 343,
                 constraints=cons, options={'maxiter': 400, 'ftol': 1e-12})
    p = np.maximum(r.x, 0)
    p /= p.sum()
    m = p @ W @ p
    Do, _ = f_and_grad(p)
    Do0, _ = f_and_grad(p0)
    rec = {'start': name, 'D_o_start': float(Do0), 'D_o_end': float(Do), 'm_over_T_end': float(m / T), 'success': bool(r.success),
           'nit': int(r.nit), 'support_1e-6': int((p > 1e-6).sum()),
           'max_kkt_violation_rel': float(((W @ p) - m)[p > 1e-6].__abs__().max() / m)}
    res['runs'].append(rec)
    print('%-12s D_o %.4f -> %.4f at m/T=%.6f (support %d, SLSQP %s, %d it; on-support |Wp-m|/m up to %.2e: not KKT)' % (
        name, Do0, Do, m / T, rec['support_1e-6'], r.success, r.nit, rec['max_kkt_violation_rel']), flush=True)
ok = [x for x in res['runs'] if x['m_over_T_end'] <= 1 + 1e-9]
res['max_D_o_below_T_any_p'] = max(x['D_o_end'] for x in ok) if ok else None
OUT.write_text(json.dumps(res, indent=1) + '\n')
print('max D_o over general p with m <= T found: %s' % res['max_D_o_below_T_any_p'])
