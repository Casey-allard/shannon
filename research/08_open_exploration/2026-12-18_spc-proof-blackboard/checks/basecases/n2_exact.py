#!/usr/bin/env python3
"""Exact rational re-check of every n = 2 class found by n2_search.py (shares no code with it).

Usage: n2_exact.py search_out.json s_as_fraction out.json
For each class (representative support S) at rational s = a/b: with M = (b I + a A(C7)) (x) (b I + a A(C7))
(integer; W = M / b^2), solve M_SS z = 1 in Fractions, p = z / sum z, m = 1 / (b^2 sum z).
Checks, all exact: p > 0 on S; (W p)_x = m on S; (W p)_y > m off S (strict complementarity);
Z^T M_SS Z positive definite (Z = [I; -1^T]) by positive pivots of symmetric elimination => strict local min.
C1 from the definitions: q(x,y) = p_x p_y W_xy / m, a = #adjacent coordinates, h = E_q[a|X], E, Vh,
r = a - h(X) - h(Y) + E, C1 = 2 Vh + E - E_q[r^2]; Theta = 2 Vh - (Var_q(a) - E); asserted identities
C1 = Theta + E_q[(h(X)-h(Y))^2] and (n = 2) Var_q(a) - E = 2 q11 - E^2, q11 = q(both coordinates adjacent).
The threshold m1(s)^2 uses the exact n = 1 minimum (n1_symbolic.py): m1 = (1+s-s^2)/(5-s-s^2) for s < 1/phi,
(1+s)/(4+2s) for s > 1/phi.
"""
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

src = json.loads(Path(sys.argv[1]).read_text())
S_ = Fr(sys.argv[2])
OUT = Path(sys.argv[3])
a_, b_ = S_.numerator, S_.denominator
STATES = [(x1, x2) for x1 in range(7) for x2 in range(7)]       # index 7*x1 + x2


def rel(u, v):
    d = (u - v) % 7
    return 0 if d == 0 else (1 if d in (1, 6) else None)


NB = []      # NB[i] = list of (j, Mij integer, a_ij, a1, a2)
for (x1, x2) in STATES:
    row = []
    for j, (y1, y2) in enumerate(STATES):
        r1, r2 = rel(x1, y1), rel(x2, y2)
        if r1 is None or r2 is None:
            continue
        mij = (a_ if r1 else b_) * (a_ if r2 else b_)
        row.append((j, mij, r1 + r2, r1, r2))
    NB.append(row)
assert all(len(r) == 9 for r in NB)
MFULL = [[0] * 49 for _ in range(49)]
for i in range(49):
    for j, mij, _, _, _ in NB[i]:
        MFULL[i][j] = mij


def solve(A, rhs):
    n = len(A)
    T = [[Fr(v) for v in row] + [Fr(r)] for row, r in zip(A, rhs)]
    for c in range(n):
        piv = next((r for r in range(c, n) if T[r][c] != 0), None)
        if piv is None:
            return None
        T[c], T[piv] = T[piv], T[c]
        inv = 1 / T[c][c]
        T[c] = [v * inv for v in T[c]]
        for r in range(n):
            if r != c and T[r][c] != 0:
                f = T[r][c]
                T[r] = [x - f * y for x, y in zip(T[r], T[c])]
    return [T[i][n] for i in range(n)]


def pos_def(R):
    n = len(R)
    A = [[Fr(v) for v in row] for row in R]
    for c in range(n):
        if A[c][c] <= 0:
            return False, c
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] / A[c][c]
                for k in range(c, n):
                    A[r][k] -= f * A[c][k]
    return True, n


def exact_class(S):
    S = list(S)
    k = len(S)
    Mss = [[MFULL[i][j] for j in S] for i in S]
    z = solve(Mss, [1] * k)
    sig = sum(z)
    p = {i: zi / sig for i, zi in zip(S, z)}
    m = Fr(1) / (sig * b_ * b_)
    ok_pos = min(p.values()) > 0
    Wp = [sum(Fr(mij, b_ * b_) * p[j] for j, mij, _, _, _ in NB[i] if j in p) for i in range(49)]
    on = all(Wp[i] == m for i in S)
    off = [Wp[y] - m for y in range(49) if y not in p]
    min_off = min(off) if off else None
    # reduced tangent form R = Z^T M_SS Z with Z = [I_{k-1}; -1^T]: R_ab = M_ab - M_a,k - M_k,b + M_kk
    R = [[Mss[i][j] - Mss[i][k - 1] - Mss[k - 1][j] + Mss[k - 1][k - 1] for j in range(k - 1)] for i in range(k - 1)]
    pd, npiv = pos_def(R)
    # C1 from the definitions
    q = {}
    for x in S:
        for y, mij, aa, a1, a2 in NB[x]:
            if y in p:
                q[(x, y)] = (p[x] * p[y] * Fr(mij, b_ * b_) / m, aa, a1 * a2)
    qX = {x: Fr(0) for x in S}
    hn = {x: Fr(0) for x in S}
    for (x, y), (v, aa, _) in q.items():
        qX[x] += v
        hn[x] += v * aa
    assert all(qX[x] == p[x] for x in S)
    h = {x: hn[x] / qX[x] for x in S}
    E = sum(v * aa for v, aa, _ in q.values())
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in S)
    Ea2 = sum(v * aa * aa for v, aa, _ in q.values())
    q11 = sum(v * both for v, _, both in q.values())
    Varr = sum(v * (aa - h[x] - h[y] + E) ** 2 for (x, y), (v, aa, _) in q.items())
    grad = sum(v * (h[x] - h[y]) ** 2 for (x, y), (v, _, _) in q.items())
    C1 = 2 * Vh + E - Varr
    Theta = 2 * Vh - (Ea2 - E * E - E)
    assert C1 == Theta + grad
    assert Ea2 - E * E - E == 2 * q11 - E * E
    assert C1 == 2 * Vh + E * E - 2 * q11 + grad
    return dict(k=k, m=m, ok_pos=ok_pos, on=on, min_off=min_off, strict_compl=(min_off is None or min_off > 0),
                tangent_pd=pd, C1=C1, Theta=Theta, E=E, Vh=Vh, q11=q11, grad=grad)


phi_inv = (5 ** 0.5 - 1) / 2
s = S_
m1 = (1 + s - s * s) / (5 - s - s * s) if float(s) < phi_inv else (1 + s) / (4 + 2 * s)
thr = m1 * m1
rows = []
bad = 0
for c in src['classes']:
    r = exact_class(c['support'])
    valid = r['ok_pos'] and r['on'] and r['strict_compl'] and r['tangent_pd']
    bad += not valid
    rows.append(dict(support=c['support'], k=r['k'], m=str(r['m']), m_float=float(r['m']), valid_strict_local_min=valid,
                     below_m1sq=r['m'] <= thr, C1=str(r['C1']), C1_float=float(r['C1']), C1_positive=r['C1'] > 0,
                     Theta_float=float(r['Theta']), Theta_positive=r['Theta'] > 0, E=float(r['E']), Vh=float(r['Vh']),
                     q11=float(r['q11']), grad=float(r['grad']), min_off_slack=float(r['min_off']),
                     float_C1=c['C1'], float_m=c['m']))
    assert abs(float(r['C1']) - c['C1']) < 1e-9 and abs(float(r['m']) - c['m']) < 1e-12
rows.sort(key=lambda r: r['m_float'])
val = [r for r in rows if r['valid_strict_local_min']]
summary = dict(s=str(s), m1=str(m1), threshold_m1sq=str(thr), threshold_float=float(thr), n_classes=len(rows),
               n_valid=len(val), n_invalid=bad, n_below=sum(r['below_m1sq'] for r in val),
               min_C1=min(r['C1_float'] for r in val), min_C1_below=min((r['C1_float'] for r in val if r['below_m1sq']),
                                                                    default=None),
               n_C1_nonpositive=sum(not r['C1_positive'] for r in val),
               n_Theta_nonpositive=sum(not r['Theta_positive'] for r in val),
               min_Theta=min(r['Theta_float'] for r in val), lowest_m=val[0]['m'], lowest_m_float=val[0]['m_float'])
print(json.dumps(summary, indent=1))
OUT.write_text(json.dumps(dict(summary=summary, classes=rows), indent=1))
