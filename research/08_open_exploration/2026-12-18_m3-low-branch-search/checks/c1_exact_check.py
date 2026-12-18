#!/usr/bin/env python3
"""Independent exact check of C1 at n=3, s=3/5 (written from the definitions in WAVE4/W4_C1N3.md section 1;
shares no code with the Grand Blackboard seats).

W = (I + s A(C7))^{tensor 3}, m = min_p p^T W p over the simplex on the 343 states of C7^3.
q(x,y) = p_x p_y W_xy / m, a(x,y) = #coordinates where x_i ~ y_i, h(x) = E_q[a | X=x], E = E_q[a],
Vh = Var_p(h), r = a - h(X) - h(Y) + E, Var_r = E_q[r^2],
C1 = 2 Vh + E - Var_r,  Theta = 2 Vh - (Var_q(a) - E)  (identity C1 = Theta + E_q[(h(X)-h(Y))^2] asserted).
"""
import itertools
import json
import sys
from fractions import Fraction as Fr

import numpy as np
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

S_ = Fr(3, 5)
STATES = list(itertools.product(range(7), repeat=3))      # index = 49*x1 + 7*x2 + x3
NBR = []                                                  # NBR[i] = [(j, W_ij, a_ij)] for W_ij != 0
for x in STATES:
    row = []
    for j, y in enumerate(STATES):
        w, a = Fr(1), 0
        for u, v in zip(x, y):
            d = (u - v) % 7
            if d in (1, 6):
                w *= S_
                a += 1
            elif d:
                w = Fr(0)
                break
        if w:
            row.append((j, w, a))
    NBR.append(row)
assert all(len(r) == 27 for r in NBR)


def fr(e):
    return Fr(int(e.numerator), int(e.denominator))


def kkt_solve(S):
    """Exact solution of W_SS p = m 1, 1^T p = 1 on support S."""
    k, pos = len(S), {i: t for t, i in enumerate(S)}
    rows = [[QQ(0)] * k for _ in range(k)]
    for t, i in enumerate(S):
        for j, w, _ in NBR[i]:
            if j in pos:
                rows[t][pos[j]] = QQ(w.numerator, w.denominator)
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)] for _ in range(k)], (k, 1), QQ))
    z = [fr(e[0]) for e in z.to_list()]
    tot = sum(z)
    return {i: z[t] / tot for t, i in enumerate(S)}


def check_kkt(p):
    Wp = [sum(p.get(j, 0) * w for j, w, _ in NBR[i]) for i in range(343)]
    m = sum(p[i] * Wp[i] for i in p)
    on = max(abs(Wp[i] - m) for i in p)
    off = min(Wp[i] - m for i in range(343) if i not in p)
    return m, on, off


def stats(p, m):
    h = {x: sum(p[y] * w * a for y, w, a in NBR[x] if y in p) / m for x in p}
    E = sum(p[x] * h[x] for x in p)
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in p)
    Ea2 = Vr = dh = Fr(0)
    for x in p:
        for y, w, a in NBR[x]:
            if y in p:
                q = p[x] * p[y] * w / m
                Ea2 += q * a * a
                r = a - h[x] - h[y] + E
                Vr += q * r * r
                dh += q * (h[x] - h[y]) ** 2
    VarA = Ea2 - E * E
    C1 = 2 * Vh + E - Vr
    Theta = 2 * Vh - (VarA - E)
    assert C1 == Theta + dh, 'identity C1 = Theta + E_q[(h(X)-h(Y))^2] failed'
    return {'m': m, 'E': E, 'Vh': Vh, 'Var_q(a)': VarA, 'Var_r': Vr, 'Theta': Theta, 'C1': C1}


def tangent_spectrum(p, m):
    """Eigenvalues of K_T (K_xy = p_y W_xy / m on functions, restricted to E_p v = 0), via the
    symmetric form diag(sqrt p) W_SS diag(sqrt p) / m on the complement of sqrt(p)."""
    S = sorted(p)
    pos = {i: t for t, i in enumerate(S)}
    Wss = np.zeros((len(S), len(S)))
    for t, i in enumerate(S):
        for j, w, _ in NBR[i]:
            if j in pos:
                Wss[t, pos[j]] = float(w)
    sq = np.sqrt(np.array([float(p[i]) for i in S]))
    M = sq[:, None] * Wss * sq[None, :] / float(m)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, : len(S) - 1]]))
    B = Q[:, 1:]
    return np.sort(np.linalg.eigvalsh(B.T @ M @ B)), Wss


def report(name, p, ref=None):
    m, on, off = check_kkt(p)
    st = stats(p, m)
    ev, Wss = tangent_spectrum(p, m)
    out = {k: float(v) for k, v in st.items()}
    out.update({'support': len(p), 'min_p': float(min(p.values())), 'kkt_on_support_residual': float(on),
                'min_off_support_slack': float(off), 'lambda_min_K_T': float(ev[0]), 'lambda_2_K_T': float(ev[1]),
                'C1_exact_sign': (st['C1'] > 0) - (st['C1'] < 0)})
    print(name, json.dumps(out, indent=None))
    if ref:
        for k, v in ref.items():
            assert abs(out[k] - v) < 1e-12 * max(1, abs(v)), (name, k, out[k], v)
        print('  matches recorded values:', ', '.join(ref))
    return st, out


S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
N87 = [17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200, 17329000, 433225, 433225, 13995880, 433225,
       433225, 17329000, 433225, 13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880, 17744896, 17329000,
       433225, 433225, 433225, 433225, 17329000, 17329000, 433225, 433225, 13995880, 13995880, 5555200, 433225, 9840640,
       9840640, 5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880, 5555200, 5555200, 17329000, 5555200,
       17329000, 433225, 433225, 13995880, 7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600, 7694080,
       10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000, 433225, 433225, 7694080, 3577600, 9840640, 978250,
       4332250, 9840640, 2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640]

if __name__ == '__main__':
    report('S62', kkt_solve(S62), {'m': 0.02873621562958997, 'E': 0.5047094267657742, 'Vh': 0.10232860682582265,
                                   'Var_q(a)': 0.8013781982205965, 'Var_r': 0.7114156802299517,
                                   'Theta': -0.09201155780317701, 'C1': -0.002049039812532148})
    report('S65', kkt_solve(S65), {'m': 0.0287654725332367, 'C1': 0.0199338770085547, 'Theta': -0.0768085150529749})
    D = 623985576
    pstar = {i: Fr(n, D) for i, n in zip(S87, N87)}
    assert sum(pstar.values()) == 1 and pstar == kkt_solve(S87), 'p* differs from the exact KKT solve on S87'
    st, out = report('p*', pstar)
    assert st['m'] == Fr(2218112, 77998197)
    print('p* exact C1 =', st['C1'])
    sys.exit(0)
