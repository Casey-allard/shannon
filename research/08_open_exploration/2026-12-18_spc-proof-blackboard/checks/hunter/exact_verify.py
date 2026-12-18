#!/usr/bin/env python3
"""Standalone exact verifier for SPC candidates at n = 3 (shares no code with hlib.py / hunt.py / track.py).

Written from the definitions in WAVE4/W4_C1N3.md section 1. Everything is exact rational arithmetic (fractions, sympy QQ):
  * W = (I + s A(C7))^{(x)3} at a rational s; KKT solve W_SS z = 1 on the given support, p = z / sum z, m = 1 / sum z;
  * checks: all p > 0 on S, on-support residual (Wp)_x - m = 0, minimum off-support slack (Wp)_x - m (strictly > 0 required);
  * C1 = 2 Vh + E - Var_r and Theta = 2 Vh - (Var_q(a) - E), with the identity C1 = Theta + E_q[(h(X) - h(Y))^2] asserted;
  * strictness: exact symmetric Gaussian elimination (all pivots > 0) of W_SS, and separately of the tangent form
    B = P^T W_SS P (P = columns e_i - e_last, a basis of {w : sum w = 0}); K_T > 0 iff B > 0;
  * the line: m_1(s) exactly by enumerating all 127 supports of the n = 1 problem (min over exact KKT points), and the value
    m_2(q) of an explicit n = 2 KKT point q (exact). T_q = m_1 * m_2(q) >= T(s); "m <= T(s)" additionally needs q to be
    the global n = 2 minimiser, which is numerical (multistart), and is reported as such.
Usage: exact_verify.py spec.json out.json
spec: {"s": "7/10", "n2_support": [...], "points": [{"label": ..., "support": [...]}, ...]}
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

spec = json.loads(Path(sys.argv[1]).read_text())
OUT = Path(sys.argv[2])
s = Fr(spec['s'])


def w1(u, v):
    d = (u - v) % 7
    if d == 0:
        return Fr(1), 0
    if d in (1, 6):
        return s, 1
    return Fr(0), None


def neighbours(n):
    states = list(itertools.product(range(7), repeat=n))
    nb = []
    for x in states:
        row = []
        for j, y in enumerate(states):
            w, a = Fr(1), 0
            for u, v in zip(x, y):
                ww, aa = w1(u, v)
                if aa is None:
                    w = None
                    break
                w *= ww
                a += aa
            if w is not None:
                row.append((j, w, a))
        nb.append(row)
    return nb


def solve(nb, S):
    k, pos = len(S), {i: t for t, i in enumerate(S)}
    rows = [[QQ(0)] * k for _ in range(k)]
    for t, i in enumerate(S):
        for j, w, _ in nb[i]:
            if j in pos:
                rows[t][pos[j]] = QQ(w.numerator, w.denominator)
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)] for _ in range(k)], (k, 1), QQ))
    z = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in z.to_list()]
    tot = sum(z)
    return {i: z[t] / tot for t, i in enumerate(S)}, 1 / tot


def kkt_check(nb, p, m):
    Wp = [sum(p.get(j, 0) * w for j, w, _ in nb[i]) for i in range(len(nb))]
    m2 = sum(p[i] * Wp[i] for i in p)
    assert m2 == m
    on = max(abs(Wp[i] - m) for i in p)
    off = [Wp[i] - m for i in range(len(nb)) if i not in p]
    return on, (min(off) if off else None), Wp


def pivots_symmetric(M):
    """exact Gaussian elimination without pivoting on a symmetric rational matrix; returns the list of pivots
    (stops at the first non-positive pivot). All pivots > 0 iff M is positive definite."""
    A = [row[:] for row in M]
    n = len(A)
    piv = []
    for k in range(n):
        d = A[k][k]
        piv.append(d)
        if d <= 0:
            return piv, False
        for i in range(k + 1, n):
            if A[i][k] == 0:
                continue
            f = A[i][k] / d
            for j in range(k + 1, n):
                if A[k][j]:
                    A[i][j] -= f * A[k][j]
    return piv, True


def c1_exact(nb, p, m):
    h = {x: sum(p[y] * w * a for y, w, a in nb[x] if y in p) / m for x in p}
    E = sum(p[x] * h[x] for x in p)
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in p)
    Ea2 = Vr = dh = Fr(0)
    for x in p:
        for y, w, a in nb[x]:
            if y in p:
                q = p[x] * p[y] * w / m
                Ea2 += q * a * a
                r = a - h[x] - h[y] + E
                Vr += q * r * r
                dh += q * (h[x] - h[y]) ** 2
    VarA = Ea2 - E * E
    C1 = 2 * Vh + E - Vr
    Th = 2 * Vh - (VarA - E)
    assert C1 == Th + dh
    return {'E': E, 'Vh': Vh, 'Var_q(a)': VarA, 'Var_r': Vr, 'Theta': Th, 'C1': C1}


def m1_exact():
    nb = neighbours(1)
    best = None
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            try:
                p, m = solve(nb, list(S))
            except Exception:
                continue
            if min(p.values()) <= 0:
                continue
            on, off, _ = kkt_check(nb, p, m)
            if on == 0 and (off is None or off >= 0) and (best is None or m < best[0]):
                best = (m, S)
    return best


nb3 = neighbours(3)
nb2 = neighbours(2)
m1, S1 = m1_exact()
res = {'s': str(s), 'm1': str(m1), 'm1_float': float(m1), 'm1_support': list(S1)}
if spec.get('n2_support'):
    p2, m2 = solve(nb2, sorted(spec['n2_support']))
    on2, off2, _ = kkt_check(nb2, p2, m2)
    assert min(p2.values()) > 0 and on2 == 0 and off2 >= 0, 'n = 2 point is not KKT'
    Tq = m1 * m2
    res.update({'m2_q': str(m2), 'm2_q_float': float(m2), 'n2_min_off_slack': float(off2), 'T_q': str(Tq), 'T_q_float': float(Tq)})
else:
    Tq = None
res['points'] = []
for pt in spec['points']:
    S = sorted(pt['support'])
    p, m = solve(nb3, S)
    pmin = min(p.values())
    on, off, Wp = kkt_check(nb3, p, m)
    pos = {i: t for t, i in enumerate(S)}
    Wss = [[Fr(0)] * len(S) for _ in S]
    for t, i in enumerate(S):
        for j, w, _ in nb3[i]:
            if j in pos:
                Wss[t][pos[j]] = w
    pivW, pdW = pivots_symmetric(Wss)
    k = len(S)
    B = [[Wss[i][j] - Wss[i][k - 1] - Wss[k - 1][j] + Wss[k - 1][k - 1] for j in range(k - 1)] for i in range(k - 1)]
    pivB, pdB = pivots_symmetric(B)
    st = c1_exact(nb3, p, m)
    out = {'label': pt['label'], 'support': k, 'm': str(m), 'm_float': float(m), 'min_p': float(pmin), 'all_p_positive': pmin > 0,
           'on_support_residual': str(on), 'min_off_support_slack': float(off), 'strict_complementarity': off > 0,
           'W_SS_positive_definite': pdW, 'min_pivot_W_SS': float(min(pivW)), 'tangent_form_positive_definite': pdB,
           'min_pivot_tangent': float(min(pivB)) if pivB else None,
           'C1': str(st['C1']) if len(str(st['C1'])) < 400 else 'long', 'C1_float': float(st['C1']),
           'C1_sign': (st['C1'] > 0) - (st['C1'] < 0), 'Theta_float': float(st['Theta']), 'E_float': float(st['E']),
           'Vh_float': float(st['Vh']), 'Var_r_float': float(st['Var_r'])}
    if Tq is not None:
        out['m_le_T_q'] = m <= Tq
        out['m_minus_T_q_float'] = float(m - Tq)
    out['strict_local_KKT_minimiser'] = bool(out['all_p_positive'] and on == 0 and off > 0 and pdB)
    res['points'].append(out)
    print(json.dumps({kk: vv for kk, vv in out.items() if kk != 'C1'}), flush=True)
OUT.write_text(json.dumps(res, indent=1) + '\n')
