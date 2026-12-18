#!/usr/bin/env python3
"""Independent exact verifier for the spectral seat's exact claims (self-contained: no imports from the other scripts,
no sympy; plain Fraction Gaussian elimination).  n = 3, s = 3/5.

Checks, for the W6 witness (support 62), the support-65 point, p* (support 87) and the product p1 (x) p2:
  (a) exact KKT: p > 0, (Wp)_x = m on S, (Wp)_z > m off S;  T = m1 m2 exactly (m1 by all 127 supports of C7, m2 on S20);
  (b) C1 = A - D with A = 2<u,(2I-K)u>_p = 4 V_h - 2 <u,Ku>_p and D = Var_q(a) - E; x = <u,Ku>/V_h, y = D/(2 V_h), C1 = 2 V_h (2 - x - y);
  (c) D = 2 q(a=2) + 6 q(a=3) - E^2  and  D = V_h + E_p[d], d(x) = Var_q(a|X=x) - E_q(a|X=x);
  (d) C1 = E_p[u^2 + g - d] with g(x) = sum_y K_xy (h(x) - h(y))^2;  tr K = 1/m;
  (e) the witness's exact relative gap (m - T)/T.
Prints exact signs and 12-digit decimals.  Usage: verify_exact.py
"""
import itertools
from fractions import Fraction as Fr

s = Fr(3, 5)
ST = list(itertools.product(range(7), repeat=3))


def w1(a, b):
    d = (a - b) % 7
    return Fr(1) if d == 0 else (s if d in (1, 6) else Fr(0))


def wa(x, y):
    w, a = Fr(1), 0
    for i in range(3):
        t = w1(x[i], y[i])
        if t == 0:
            return Fr(0), 0
        w *= t
        a += t != 1
    return w, a


def solve(M, rhs):
    n = len(M)
    A = [row[:] + [rhs[i]] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [vr - f * vc for vr, vc in zip(A[r], A[c])]
    return [A[r][n] for r in range(n)]


def kkt(states, allstates, wfun):
    z = solve([[wfun(x, y)[0] if isinstance(wfun(x, y), tuple) else wfun(x, y) for y in states] for x in states], [Fr(1)] * len(states))
    tot = sum(z)
    p = {x: z[i] / tot for i, x in enumerate(states)}
    return p, 1 / tot


def stats(S_idx):
    states = [ST[i] for i in sorted(S_idx)]
    p, m = kkt(states, ST, wa)
    assert all(v > 0 for v in p.values())
    field = {z: sum(p[y] * wa(z, y)[0] for y in states) for z in ST}
    assert all(field[x] == m for x in states) and all(field[z] > m for z in ST if z not in p)
    K = {x: [(y, p[y] * wa(x, y)[0] / m, wa(x, y)[1]) for y in states if wa(x, y)[0] != 0] for x in states}
    assert all(sum(k for _, k, _ in K[x]) == 1 for x in states)
    assert sum(k for x in states for y, k, _ in K[x] if y == x) == 1 / m                  # tr K = 1/m
    h = {x: sum(k * a for _, k, a in K[x]) for x in states}
    E = sum(p[x] * h[x] for x in states)
    u = {x: h[x] - E for x in states}
    Vh = sum(p[x] * u[x] ** 2 for x in states)
    Kuu = sum(p[x] * k * u[x] * u[y] for x in states for y, k, _ in K[x])
    law = [sum(p[x] * k for x in states for _, k, a in K[x] if a == j) for j in range(4)]
    Ea2 = sum(j * j * law[j] for j in range(4))
    D = Ea2 - E * E - E
    A = 4 * Vh - 2 * Kuu
    C1 = A - D
    d = {x: sum(k * a * a for _, k, a in K[x]) - h[x] ** 2 - h[x] for x in states}
    g = {x: sum(k * (h[x] - h[y]) ** 2 for y, k, _ in K[x]) for x in states}
    assert D == 2 * law[2] + 6 * law[3] - E * E
    assert D == Vh + sum(p[x] * d[x] for x in states)
    assert C1 == sum(p[x] * (u[x] ** 2 + g[x] - d[x]) for x in states)
    x_, y_ = Kuu / Vh, D / (2 * Vh)
    assert C1 == 2 * Vh * (2 - x_ - y_)
    return m, {'C1': C1, 'A': A, 'D': D, 'Vh': Vh, 'x': x_, 'y': y_, 'q3': law[3]}


if __name__ == '__main__':
    best = None
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            try:
                z = solve([[w1(a, b) for b in S] for a in S], [Fr(1)] * r)
            except StopIteration:
                continue
            if min(z) <= 0:
                continue
            m = 1 / sum(z)
            p = {a: z[i] * m for i, a in enumerate(S)}
            if all(sum(w1(c, a) * p.get(a, 0) for a in range(7)) >= m for c in range(7)):
                best = m if best is None else min(best, m)
    m1 = best
    S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
    st2 = [(i // 7, i % 7) for i in S20]
    z = solve([[w1(a[0], b[0]) * w1(a[1], b[1]) for b in st2] for a in st2], [Fr(1)] * 20)
    m2 = 1 / sum(z)
    p2 = {a: z[i] * m2 for i, a in enumerate(st2)}
    assert all(v > 0 for v in p2.values())
    assert all(sum(w1(c[0], b[0]) * w1(c[1], b[1]) * p2.get(b, 0) for b in itertools.product(range(7), repeat=2)) >= m2
               for c in itertools.product(range(7), repeat=2))
    T = m1 * m2
    print('m1 =', m1, ' m2 =', m2, ' T =', T, '=', float(T))
    pts = {
        'witness S62': [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142,
                        143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280,
                        290, 292, 295, 300, 302, 305, 307, 310, 319, 337],
        'S65': [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142,
                152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283,
                290, 292, 300, 301, 302, 304, 306, 319, 337],
        'p* S87': [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127, 129, 136,
                   151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240, 253, 254, 255, 257,
                   262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330,
                   337, 338, 339, 342]}
    for name, S in pts.items():
        m, r = stats(S)
        print('%-12s m=%.12f (m-T)/T=%+.6f [sign %s] C1=%+.12f = A %.12f - D %.12f | x=%.9f y=%.9f | q(a=3)=%.6f'
              % (name, float(m), float((m - T) / T), '+' if m > T else '-', float(r['C1']), float(r['A']), float(r['D']), float(r['x']),
                 float(r['y']), float(r['q3'])))
    print('all exact identity checks passed')
