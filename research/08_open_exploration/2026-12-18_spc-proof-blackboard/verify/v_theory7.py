#!/usr/bin/env python3
"""theory-7, own method: maximise D_o(p) = Var_q(a) - E_q(a) over the simplex subject to m(p) = p^T W p <= T
by projected gradient ascent (Euclidean projection onto the simplex), restoring m <= T after every step by mixing
toward p* (m(p*) < T).  Every reported point is re-evaluated in exact rational arithmetic after rounding p to a
rational vector (so 'm <= T' and D_o are exact for the reported point)."""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

import v_points_s35_supports as SU
from vlib import Point, Space

HERE = Path(__file__).resolve().parent
s = Fr(3, 5)
sp3 = Space(3, s)
sf = 0.6
T = Fr(4436224, 154985611)
Tf = float(T)
Wf = np.zeros((343, 343))
Ac = np.zeros((343, 343))
for x in range(343):
    for y, a, _ in sp3.nbr[x]:
        Wf[x, y] = sf ** a
        Ac[x, y] = a
WA, WA2 = Wf * Ac, Wf * Ac ** 2


def Do_grad(v):
    m = v @ Wf @ v
    a1, a2 = v @ WA @ v, v @ WA2 @ v
    E, E2 = a1 / m, a2 / m
    gm, g1, g2 = 2 * Wf @ v, 2 * WA @ v, 2 * WA2 @ v
    gE, gE2 = (g1 - E * gm) / m, (g2 - E2 * gm) / m
    return E2 - E * E - E, gE2 - 2 * E * gE - gE, m


def proj_simplex(y):
    u = np.sort(y)[::-1]
    css = np.cumsum(u)
    rho = np.nonzero(u * np.arange(1, len(y) + 1) > (css - 1))[0][-1]
    th = (css[rho] - 1) / (rho + 1)
    return np.maximum(y - th, 0)


def vec(sup):
    P = Point(sp3, sup)
    v = np.zeros(343)
    for x in P.S:
        v[x] = float(P.p[x])
    return v


ps = vec(SU.S87)


def restore(v):
    if v @ Wf @ v <= Tf * (1 - 1e-13):
        return v
    lo, hi = 0.0, 1.0
    for _ in range(60):
        t = (lo + hi) / 2
        w = (1 - t) * v + t * ps
        if w @ Wf @ w <= Tf * (1 - 1e-13):
            hi = t
        else:
            lo = t
    return (1 - hi) * v + hi * ps


def exact_eval(v):
    """round to rationals with denominator 10^12, renormalise exactly, and evaluate m and D_o exactly"""
    q = {x: Fr(int(round(v[x] * 10 ** 12)), 10 ** 12) for x in range(343) if v[x] > 1e-13}
    tot = sum(q.values())
    q = {x: c / tot for x, c in q.items()}
    m = Fr(0)
    a1 = Fr(0)
    a2 = Fr(0)
    for x, px in q.items():
        for y, a, _ in sp3.nbr[x]:
            py = q.get(y)
            if py:
                t = px * py * sp3.spow[a]
                m += t
                a1 += t * a
                a2 += t * a * a
    E, E2 = a1 / m, a2 / m
    return m, E2 - E * E - E


rng = np.random.default_rng(11)
starts = {'S57': vec(SU.S57), 'p*': ps.copy(), 'S63': vec(SU.S63), 'S59': vec(SU.S59)}
for t in range(4):
    starts['mix%d' % t] = restore(0.5 * vec(SU.S57) + 0.5 * rng.dirichlet(np.ones(343)))
best = None
rows = []
for nm, v in starts.items():
    v = restore(v)
    eta = 1e-3
    Do, g, m = Do_grad(v)
    for it in range(6000):
        w = restore(proj_simplex(v + eta * g))
        Dw, gw, mw = Do_grad(w)
        if Dw > Do:
            v, Do, g = w, Dw, gw
            eta = min(eta * 1.2, 0.05)
        else:
            eta *= 0.5
            if eta < 1e-12:
                break
    me, De = exact_eval(v)
    rows.append({'start': nm, 'D_o_float': float(Do), 'exact_m_le_T': me <= T, 'exact_D_o': float(De),
                 'support_1e-9': int((v > 1e-9).sum())})
    print('start %-5s -> D_o = %.4f (exact D_o of rounded point %.4f, m <= T exactly: %s, |supp| %d)' % (
        nm, Do, float(De), me <= T, int((v > 1e-9).sum())), flush=True)
    if me <= T and (best is None or De > best[0]):
        best = (De, nm, v)
np.save(HERE / 'v_theory7_best_p.npy', best[2])
(HERE / 'v_theory7.json').write_text(json.dumps({'rows': rows, 'best_exact_D_o': float(best[0]), 'best_start': best[1]},
                                                indent=1) + '\n')
print('best exact D_o with m <= T: %.4f (start %s)' % (float(best[0]), best[1]))
sys.exit(0)
