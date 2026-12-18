#!/usr/bin/env python3
"""Spectral seat: can the product bound see the diagonal mass?  Translation-invariant DNN relaxation of m_3(s) with
the extra linear constraint  q(a=3) >= c,  i.e.  <s^3 A^(x)3, X> >= c <W, X>.

All data (W, J, A^(x)3) are invariant under translations of Z_7^3, so averaging a feasible X over translations keeps it
feasible with the same objective; WLOG X_xy = phi(y - x).  Then X >= 0 <=> phi >= 0, X PSD <=> phi_hat(k) >= 0 for all k
(Fourier, phi symmetric), <J,X> = 343 sum phi = 1, <W,X> = 343 sum_z W(z) phi(z).  The LP value v(c) is a lower bound on
m(p) for EVERY p in the simplex with q_p(a=3) >= c (not only KKT points).  Calibration: v(0) must equal the W6_B3 level-0
translation-invariant DNN value 0.0273842934 (= theta^-3).  If v(c) > T for some c, then 'q(a=3) >= c => m > T' holds
for all p.  Float64 LP (HiGHS); a positive outcome would need an exact dual certificate before any claim.
Usage: dnn_diag_lp.py out.json
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

out = {}
for s in (0.6, 0.615):
    Z = list(itertools.product(range(7), repeat=3))
    w = {0: 1.0, 1: s, 6: s}
    Wz = np.array([np.prod([w.get(c, 0.0) for c in z]) for z in Z])
    diag = np.array([1.0 if all(c in (1, 6) for c in z) else 0.0 for z in Z])
    F = np.array([[np.cos(2 * np.pi * np.dot(k, z) / 7) for z in Z] for k in Z])      # phi_hat(k) = sum_z phi(z) cos(2 pi k.z/7)
    neg = [Z.index(tuple((-c) % 7 for c in z)) for z in Z]
    A_sym = np.zeros((343, 343))
    for i, j in enumerate(neg):
        A_sym[i, i] += 1
        A_sym[i, j] -= 1                                                              # phi(z) = phi(-z)
    res = {}
    for c in (0.0, 0.02, 0.04, 0.06, 0.07, 0.08, 0.12, 0.16, 0.20, 0.24, 0.30):
        A_ub = np.vstack([-F, -(s ** 3 * diag - c * Wz)[None, :]])
        b_ub = np.zeros(344)
        A_eq = np.vstack([343 * np.ones((1, 343)), A_sym])
        b_eq = np.r_[1.0, np.zeros(343)]
        r = linprog(343 * Wz, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * 343, method='highs')
        res[str(c)] = r.fun if r.status == 0 else 'status %d' % r.status
        print('s=%.3f c=%.2f  v(c) = %s' % (s, c, '%.10f' % r.fun if r.status == 0 else r.message), flush=True)
    out[str(s)] = res
Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')
