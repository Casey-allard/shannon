#!/usr/bin/env python3
"""Exact rational check (s = 3/5, n = 3) of the marginal-lens claims, written from the definitions
(W4_C1N3 section 1); it shares no code with mlib.py or with earlier campaigns' exact scripts.

Points: the Wave 6 witness (support S62), p* (support S87) and BLK = p1 (x) p2 (p1 the n = 1 minimiser, p2 the
n = 2 S20 branch point). For each: exact KKT solve, positivity of weights and off-support slacks, positive
definiteness of the tangent form (integer Bareiss), m, C1, Theta, the three split gains m(p_k) m(p_rest) - m,
relative gains, prod3 - m, CC = 2 sum_{i<j} Cov_q(a_i, a_j), q(111), and the identity
Theta = 2 Vh + sum_i E_i^2 - CC (operation_c7_crash/phase5/lc-proof section 3(c)) in exact arithmetic.
Then the exact comparisons used in the report (threshold obstruction for every gain statistic).
"""
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

S = F(3, 5)
w1 = [[F(1) if a == b else (S if (a - b) % 7 in (1, 6) else F(0)) for b in range(7)] for a in range(7)]
states3 = list(itertools.product(range(7), repeat=3))       # index 49 x1 + 7 x2 + x3
states2 = list(itertools.product(range(7), repeat=2))


def wprod(x, y):
    v = F(1)
    for a, b in zip(x, y):
        v *= w1[a][b]
        if v == 0:
            return v
    return v


def adj(a, b):
    return 1 if (a - b) % 7 in (1, 6) else 0


def kkt_exact(sts, sup):
    """Exact solution of W_SS z = 1; p = z / sum z, m = 1 / sum z (W over QQ)."""
    k = len(sup)
    rows = [[QQ(wprod(sts[i], sts[j]).numerator, wprod(sts[i], sts[j]).denominator) for j in sup] for i in sup]
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)] for _ in range(k)], (k, 1), QQ)).to_list()
    z = [F(int(e[0].numerator), int(e[0].denominator)) for e in z]
    tot = sum(z)
    return {i: zi / tot for i, zi in zip(sup, z)}, 1 / tot


def check_kkt(sts, p, m):
    sup = sorted(p)
    assert all(v > 0 for v in p.values()), 'non-positive weight'
    off = []
    for x in range(len(sts)):
        f = sum(p[y] * wprod(sts[x], sts[y]) for y in sup)
        if x in p:
            assert f == m, 'on-support residual'
        else:
            off.append(f - m)
    assert min(off) > 0, 'off-support slack not strictly positive'
    return min(off)


def tangent_pd(sts, p):
    """Integer Bareiss on the reduced tangent form B_ij = M_ij + M_ll - M_il - M_lj (M = 125 W_SS)."""
    sup = sorted(p)
    Mi = [[int(125 * wprod(sts[i], sts[j])) for j in sup] for i in sup]
    L = len(sup) - 1
    B = [[Mi[i][j] + Mi[L][L] - Mi[i][L] - Mi[L][j] for j in range(L)] for i in range(L)]
    prev = 1
    piv = []
    for k in range(L):
        if B[k][k] <= 0:
            return False, piv
        piv.append(B[k][k])
        for i in range(k + 1, L):
            for j in range(k + 1, L):
                B[i][j] = (B[i][j] * B[k][k] - B[i][k] * B[k][j]) // prev
        prev = B[k][k]
    return True, piv


def marg(p, keep):
    out = {}
    for i, v in p.items():
        key = tuple(states3[i][k] for k in keep)
        out[key] = out.get(key, F(0)) + v
    return out


def energy(mu):
    keys = list(mu)
    return sum(mu[a] * mu[b] * wprod(a, b) for a in keys for b in keys)


def analyse(name, p, m):
    sup = sorted(p)
    q = {}
    for x in sup:
        for y in sup:
            w = wprod(states3[x], states3[y])
            if w:
                q[(x, y)] = p[x] * p[y] * w / m
    ak = lambda k, x, y: adj(states3[x][k], states3[y][k])
    Ek = [sum(v * ak(k, x, y) for (x, y), v in q.items()) for k in range(3)]
    E = sum(Ek)
    h = {x: F(0) for x in sup}
    for (x, y), v in q.items():
        h[x] += v * sum(ak(k, x, y) for k in range(3)) / p[x]
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in sup)
    Ea2 = sum(v * sum(ak(k, x, y) for k in range(3)) ** 2 for (x, y), v in q.items())
    Var = Ea2 - E * E
    Theta = 2 * Vh - (Var - E)
    Dd = sum(v * (h[x] - h[y]) ** 2 for (x, y), v in q.items())
    C1 = Theta + Dd
    cov = []
    for k, l in ((0, 1), (0, 2), (1, 2)):
        cov.append(sum(v * ak(k, x, y) * ak(l, x, y) for (x, y), v in q.items()) - Ek[k] * Ek[l])
    CC = 2 * sum(cov)
    assert Theta == 2 * Vh + sum(e * e for e in Ek) - CC, 'Bernoulli identity fails exactly'
    q111 = sum(v for (x, y), v in q.items() if all(ak(k, x, y) for k in range(3)))
    rest = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
    mk = [energy(marg(p, (k,))) for k in range(3)]
    mr = [energy(marg(p, rest[k])) for k in range(3)]
    gains = [mk[k] * mr[k] - m for k in range(3)]
    rel = [1 - m / (mk[k] * mr[k]) for k in range(3)]
    prod3 = mk[0] * mk[1] * mk[2]
    return dict(name=name, m=m, C1=C1, Theta=Theta, Vh=Vh, D=Dd, CC=CC, q111=q111, mk=mk, mr=mr,
                gains=gains, rel=rel, prod3_minus_m=prod3 - m)


if __name__ == '__main__':
    S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139,
           140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268,
           275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
    S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120,
           122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209,
           211, 227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293,
           301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
    S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
    # n = 1 minimiser on support {0, 2, 4, 5, 6} and n = 2 branch point on S20
    st1 = [(a,) for a in range(7)]
    p1, m1 = kkt_exact(st1, [0, 2, 4, 5, 6])
    check_kkt(st1, p1, m1)
    assert m1 == F(31, 101)
    p2, m2 = kkt_exact(states2, S20)
    check_kkt(states2, p2, m2)
    T = m1 * m2
    blk = {}
    for a, u in p1.items():                    # keys are state indices: a in Z7, i = 7 x2 + x3 in Z7^2
        for i, v in p2.items():
            blk[49 * a + i] = u * v
    pts = []
    for name, sup in (('witness S62', S62), ('p* S87', S87)):
        p, m = kkt_exact(states3, sup)
        sl = check_kkt(states3, p, m)
        pd, piv = tangent_pd(states3, p)
        assert pd, name + ': tangent form not positive definite'
        pts.append((analyse(name, p, m), float(sl), len(piv)))
    mb = sum(blk[x] * blk[y] * wprod(states3[x], states3[y]) for x in blk for y in blk)
    assert mb == T
    sl = check_kkt(states3, blk, mb)
    pd, piv = tangent_pd(states3, blk)
    assert pd, 'BLK tangent form not PD'
    pts.append((analyse('BLK = p1 (x) p2', blk, mb), float(sl), len(piv)))
    W_, P_, B_ = pts[0][0], pts[1][0], pts[2][0]
    # exact facts used in the report
    assert W_['m'] > T and W_['C1'] < 0 and all(g > 0 for g in W_['gains'])
    assert all(W_['m'] < m1 * r for r in W_['mr']) and all(W_['m'] < k * m2 for k in W_['mk'])
    assert P_['m'] <= T and B_['m'] == T and P_['C1'] > 0 and B_['C1'] > 0
    stat = {'min gain': lambda d: min(d['gains']), 'max gain': lambda d: max(d['gains']),
            'sum gain': lambda d: sum(d['gains']), 'min rel. gain': lambda d: min(d['rel']),
            'max rel. gain': lambda d: max(d['rel']), 'prod3 - m': lambda d: d['prod3_minus_m']}
    bracket = {}
    for k, f in stat.items():
        assert f(B_) < f(W_) < f(P_), k
        bracket[k] = [float(f(B_)), float(f(W_)), float(f(P_))]
    out = {'T': float(T), 'm1': str(m1), 'm2': float(m2), 'points': [], 'bracket_BLK_witness_pstar': bracket}
    for d, slack, npiv in pts:
        rec = {k: (float(v) if not isinstance(v, (list, str)) else ([float(x) for x in v] if isinstance(v, list) else v))
               for k, v in d.items()}
        rec.update({'m_minus_T': float(d['m'] - T), 'min_off_support_slack': slack, 'positive_bareiss_pivots': npiv,
                    'C1_sign': (d['C1'] > 0) - (d['C1'] < 0)})
        out['points'].append(rec)
        print('%-16s m-T=%+.4e C1=%+.6f Theta=%+.6f CC=%.6f q111=%.6f gains=%s rel=%s (tangent PD, %d pivots)' % (
            d['name'], rec['m_minus_T'], rec['C1'], rec['Theta'], rec['CC'], rec['q111'],
            ['%.4e' % g for g in rec['gains']], ['%.4f' % g for g in rec['rel']], npiv))
    print('exact: witness has every split gain > 0 and lies below m1*m(p_rest) and m(p_k)*m2 in every split; '
          'BLK < witness < p* for min/max/sum gain, min/max relative gain and prod3 - m')
    # the below-line point with the largest CC found by cc_ascent.py (s = 0.6): CC above the witness, C1 > 0
    S63 = [2, 3, 9, 18, 22, 24, 25, 35, 38, 49, 54, 60, 61, 69, 82, 83, 85, 96, 100, 113, 122, 126, 136, 151, 158, 160,
           164, 173, 176, 187, 189, 194, 204, 209, 211, 217, 223, 227, 230, 234, 235, 240, 243, 255, 257, 267, 268, 270,
           274, 284, 286, 287, 291, 299, 301, 302, 306, 321, 331, 334, 336, 337, 338]
    p, m = kkt_exact(states3, S63)
    sl = check_kkt(states3, p, m)
    pd, piv = tangent_pd(states3, p)
    assert pd
    H = analyse('high-CC S63', p, m)
    assert H['m'] < T and H['CC'] > W_['CC'] and H['C1'] > 0
    print('high-CC S63       m-T=%+.4e C1=%+.6f CC=%.6f (> witness CC %.6f) q111=%.6f 2Vh=%.6f (tangent PD, %d pivots)' % (
        float(H['m'] - T), float(H['C1']), float(H['CC']), float(W_['CC']), float(H['q111']), float(2 * H['Vh']), len(piv)))
    out['high_CC_point'] = {'support': S63, 'm_minus_T': float(H['m'] - T), 'C1': float(H['C1']), 'CC': float(H['CC']),
                            'q111': float(H['q111']), 'Vh': float(H['Vh']), 'D': float(H['D']),
                            'min_off_support_slack': float(sl), 'positive_bareiss_pivots': len(piv)}
    # the low-C1 below-line point S59 found by the q(111)-capped C1 descent (s = 0.6)
    S59 = [13, 15, 17, 24, 26, 28, 29, 40, 42, 47, 51, 53, 60, 62, 74, 76, 83, 87, 89, 105, 114, 123, 127, 128, 141, 146,
           150, 159, 161, 174, 175, 181, 186, 193, 195, 197, 206, 219, 221, 231, 233, 249, 251, 260, 265, 266, 273, 280,
           284, 285, 295, 296, 298, 305, 311, 318, 320, 331, 332]
    p, m = kkt_exact(states3, S59)
    sl = check_kkt(states3, p, m)
    pd, piv = tangent_pd(states3, p)
    assert pd
    L = analyse('low-C1 S59', p, m)
    assert L['m'] < T and L['C1'] > 0
    print('low-C1 S59        m-T=%+.4e C1=%+.6f Theta=%+.6f (sign %+d) CC=%.6f q111=%.6f gains=%s (tangent PD, %d pivots, min slack %.2e)' % (
        float(L['m'] - T), float(L['C1']), float(L['Theta']), (L['Theta'] > 0) - (L['Theta'] < 0), float(L['CC']),
        float(L['q111']), ['%.4e' % float(g) for g in L['gains']], len(piv), float(sl)))
    out['low_C1_point_S59'] = {'support': S59, 'm_minus_T': float(L['m'] - T), 'C1': float(L['C1']),
                               'Theta': float(L['Theta']), 'Theta_sign': (L['Theta'] > 0) - (L['Theta'] < 0),
                               'CC': float(L['CC']), 'q111': float(L['q111']), 'gains': [float(g) for g in L['gains']],
                               'min_off_support_slack': float(sl), 'positive_bareiss_pivots': len(piv)}
    (Path(__file__).resolve().parent / 'exact_marginals.json').write_text(json.dumps(out, indent=1) + '\n')
    sys.exit(0)
