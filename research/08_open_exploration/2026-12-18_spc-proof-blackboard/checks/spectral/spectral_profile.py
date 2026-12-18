#!/usr/bin/env python3
"""Spectral seat, SPC proof blackboard: exact KKT data and the spectral profile of C1 at n = 3.

Written from the definitions (W4_C1N3 section 1); shares no code with other seats or campaigns.
For a support S at rational s:
  * exact rational KKT solve W_SS p = m 1, 1^T p = 1; exact checks p > 0, (Wp)_z > m off S;
  * exact rational E, Var_q(a), D = Var_q(a) - E (Poisson defect), V_h, <u,Ku>_p, Var_r,
    A = 2<u,(2I-K)u>_p = 4 V_h - 2 <u,Ku>_p, C1 = A - D (identity C1 = 2V_h + E - Var_r asserted exactly),
    the q-law of a, coordinate means mu_i and covariances Cov_q(a_i, a_j)  (D = -sum mu_i^2 + 2 sum_{i<j} Cov_ij);
  * float64: spectrum of K_T, coefficients c_j^2 of u in K's p-orthonormal eigenbasis, band summary;
  * float64: Fourier profile p_hat(k) on Z_7^3, Lambda(k) = prod_i (1 + 2 s cos(2 pi k_i / 7)), m = sum Lambda |p_hat|^2 / 343.
Usage: spectral_profile.py out.json
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from math import lcm
from pathlib import Path

import numpy as np
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
STATES = list(itertools.product(range(7), repeat=3))         # index 49 x1 + 7 x2 + x3


def neighbours():
    """For each state x: list of (y, a(x,y), adjacency pattern) with W_xy != 0 (each coordinate equal or adjacent)."""
    out = []
    for x in STATES:
        row = []
        for d in itertools.product((-1, 0, 1), repeat=3):
            y = tuple((xi + di) % 7 for xi, di in zip(x, d))
            row.append((49 * y[0] + 7 * y[1] + y[2], sum(1 for di in d if di), tuple(1 if di else 0 for di in d)))
        out.append(row)
    return out


NB = neighbours()


def kkt_exact(S, s):
    k, pos = len(S), {x: t for t, x in enumerate(S)}
    rows = [[QQ(0)] * k for _ in range(k)]
    for t, x in enumerate(S):
        for y, a, _ in NB[x]:
            if y in pos:
                w = s ** a
                rows[t][pos[y]] = QQ(w.numerator, w.denominator)
    z = DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)]] * k, (k, 1), QQ)).to_list()
    z = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in z]
    L = lcm(*[e.denominator for e in z])
    N = [int(e * L) for e in z]
    tot = sum(N)
    return {x: Fr(N[t], tot) for t, x in enumerate(S)}


def exact_stats(p, s):
    Wp = {}
    for x in range(343):
        Wp[x] = sum((p[y] * s ** a for y, a, _ in NB[x] if y in p), Fr(0))
    m = sum(p[x] * Wp[x] for x in p)
    assert all(Wp[x] == m for x in p), 'not a KKT point on its support'
    assert all(v > 0 for v in p.values()), 'non-positive weight'
    slack = min(Wp[x] - m for x in range(343) if x not in p)
    h = {x: sum((p[y] * s ** a * a for y, a, _ in NB[x] if y in p), Fr(0)) / m for x in p}
    E = sum(p[x] * h[x] for x in p)
    u = {x: h[x] - E for x in p}
    Vh = sum(p[x] * u[x] ** 2 for x in p)
    Kuu = Ea2 = Vr = Fr(0)
    law = [Fr(0)] * 4
    mu = [Fr(0)] * 3
    co = [[Fr(0)] * 3 for _ in range(3)]
    for x in p:
        for y, a, pat in NB[x]:
            if y in p:
                q = p[x] * p[y] * s ** a / m
                Kuu += q * u[x] * u[y]
                Ea2 += q * a * a
                r = a - h[x] - h[y] + E
                Vr += q * r * r
                law[a] += q
                for i in range(3):
                    if pat[i]:
                        mu[i] += q
                        for j in range(3):
                            if pat[j]:
                                co[i][j] += q
    VarA = Ea2 - E * E
    D = VarA - E
    A = 4 * Vh - 2 * Kuu
    C1 = A - D
    assert C1 == 2 * Vh + E - Vr, 'identity C1 = 2 V_h + E - Var_r failed'
    assert sum(law) == 1 and sum(mu) == E
    cov = [[co[i][j] - mu[i] * mu[j] for j in range(3)] for i in range(3)]
    assert D == -sum(x * x for x in mu) + 2 * (cov[0][1] + cov[0][2] + cov[1][2])
    return {'m': m, 'E': E, 'Var_q(a)': VarA, 'D': D, 'Vh': Vh, 'Kuu': Kuu, 'Var_r': Vr, 'A': A, 'C1': C1,
            'Theta': 2 * Vh - D, 'Gamma': Vh - Kuu, 'min_slack': slack, 'min_p': min(p.values()),
            'law_a': law, 'mu': mu, 'cov12': cov[0][1], 'cov13': cov[0][2], 'cov23': cov[1][2]}


def W_float(s):
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = float(s)
    return np.kron(np.kron(W1, W1), W1)


def spectral(p, s):
    S = sorted(p)
    ps = np.array([float(p[x]) for x in S])
    W = W_float(s)[np.ix_(S, S)]
    A3 = np.zeros((len(S), len(S)))
    pos = {x: t for t, x in enumerate(S)}
    for x in S:
        for y, a, _ in NB[x]:
            if y in pos:
                A3[pos[x], pos[y]] = a
    m = ps @ W @ ps
    h = (W * A3) @ ps / m
    u = h - ps @ h
    sq = np.sqrt(ps)
    Msym = sq[:, None] * W * sq[None, :] / m                  # similar to K; eigenvector sqrt(p), eigenvalue 1
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    B = Q[:, 1:]                                               # orthonormal basis of sqrt(p)^perp  (= T in the symmetric picture)
    lamT, V = np.linalg.eigh(B.T @ Msym @ B)
    cT = (B @ V).T @ (sq * u)                                  # c_j = <u, psi_j>_p for the p-orthonormal eigenfunctions of K_T
    Vh = float(np.sum(cT ** 2))
    bands = [(0, .05), (.05, .2), (.2, .5), (.5, .8), (.8, .98), (.98, 1 + 1e-9)]
    band = {'%.2f-%.2f' % b: float(np.sum(cT[(lamT >= b[0]) & (lamT < b[1])] ** 2) / Vh) for b in bands}
    order = np.argsort(-cT ** 2)
    top_modes = [[float(lamT[j]), float(cT[j] ** 2 / Vh)] for j in order[:6]]
    return {'lambda_min_KT': float(lamT.min()), 'lambda_max_KT': float(lamT.max()), 'n_lambda_ge_0.999': int(np.sum(lamT > 0.999)),
            'trace_KT': float(lamT.sum()), 'one_over_m_minus_1': float(1 / m - 1),
            'x=<u,Ku>/Vh': float(np.sum(cT ** 2 * lamT) / Vh), 'A_spectral': float(2 * np.sum(cT ** 2 * (2 - lamT))),
            'Vh_band_fractions': band, 'top_modes_[lambda,share]': top_modes, 'Vh_spectral': Vh,
            'spectrum_KT': sorted(float(v) for v in lamT), 'c2_by_mode': [[float(lamT[j]), float(cT[j] ** 2)] for j in range(len(lamT))]}


def fourier(p, s):
    P = np.zeros((7, 7, 7))
    for x, v in p.items():
        P[STATES[x]] = float(v)
    F = np.fft.fftn(P)
    th = 2 * np.pi * np.arange(7) / 7
    mu1 = 1 + 2 * float(s) * np.cos(th)
    Lam = mu1[:, None, None] * mu1[None, :, None] * mu1[None, None, :]
    pw = np.abs(F) ** 2 / 343
    cls = np.array([0, 1, 2, 3, 3, 2, 1])
    out = {}
    for k in itertools.product(range(7), repeat=3):
        t = ''.join(str(c) for c in sorted(cls[list(k)]))
        o = out.setdefault(t, [0.0, 0.0, 0.0])
        o[0] += pw[k]
        o[1] += Lam[k] * pw[k]
        o[2] = float(Lam[k])
    m = float(np.sum(Lam * pw))
    neg = float(np.sum(np.minimum(Lam, 0) * pw))
    return {'m_fourier': m, 'negative_energy': neg, 'by_type_[mass,energy,Lambda]': {k: [float(v[0]), float(v[1]), v[2]] for k, v in sorted(out.items())}}


def product_point(s):
    """p1 (x) p2: best n = 1 point times the n = 2 S20 branch point (both by exact active-set search)."""
    W1 = [[(Fr(1) if i == j else s if (i - j) % 7 in (1, 6) else Fr(0)) for j in range(7)] for i in range(7)]
    best = None
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            M = DomainMatrix([[QQ(W1[i][j].numerator, W1[i][j].denominator) for j in S] for i in S], (r, r), QQ)
            try:
                z = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in M.lu_solve(DomainMatrix([[QQ(1)]] * r, (r, 1), QQ)).to_list()]
            except Exception:
                continue
            if min(z) <= 0:
                continue
            p = {i: z[t] / sum(z) for t, i in enumerate(S)}
            m = 1 / sum(z)
            if all(sum(W1[i][j] * p.get(j, 0) for j in range(7)) >= m for i in range(7)) and (best is None or m < best[1]):
                best = (p, m)
    p1, m1 = best
    S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
    k = 20
    rows = [[QQ(0)] * k for _ in range(k)]
    for a_, x in enumerate(S20):
        for b_, y in enumerate(S20):
            w = W1[x // 7][y // 7] * W1[x % 7][y % 7]
            rows[a_][b_] = QQ(w.numerator, w.denominator)
    z = [Fr(int(e[0].numerator), int(e[0].denominator)) for e in DomainMatrix(rows, (k, k), QQ).lu_solve(DomainMatrix([[QQ(1)]] * k, (k, 1), QQ)).to_list()]
    p2 = {x: z[t] / sum(z) for t, x in enumerate(S20)}
    m2 = 1 / sum(z)
    assert min(p2.values()) > 0
    for x in range(49):                                      # exact KKT check of the n = 2 point
        assert sum(W1[x // 7][y // 7] * W1[x % 7][y % 7] * p2.get(y, 0) for y in range(49)) >= m2
    p = {49 * i + y: p1[i] * p2[y] for i in p1 for y in p2}
    return p, m1, m2


def load_points(s_label):
    pts = {}
    if s_label == '3/5':
        pts['S62_witness'] = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139,
                              140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266,
                              268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
        pts['S65'] = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137,
                      139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268,
                      275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
        pts['pstar_S87'] = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120,
                            122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209,
                            211, 227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293,
                            301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
        pts['B_S85'] = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
                        127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227,
                        238, 240, 253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301, 302, 303, 306,
                        318, 320, 321, 325, 327, 330, 335, 337, 338, 339, 342]
        src = HERE.parents[2] / '2026-12-18_subproduct-c1-conjecture' / 'checks' / 'spc2_out.json'
    else:
        src = HERE.parents[2] / '2026-12-18_subproduct-c1-conjecture' / 'checks' / 'spc615_out.json'
    d = json.loads(src.read_text())
    for name in ('free', 'sub'):
        for t, e in enumerate(d[name]):
            pts['%s_end_%02d' % (name, t)] = e['end_support']
    return pts, d['T_best_product']


def f(v):
    return float(v) if isinstance(v, Fr) else v


if __name__ == '__main__':
    out = {}
    for s_label in ('3/5', '123/200'):
        s = Fr(s_label)
        pts, T_float = load_points(s_label)
        prod, m1, m2 = product_point(s)
        T = m1 * m2
        assert abs(float(T) - T_float) < 1e-12, (float(T), T_float)
        rows = {}
        items = [('product_p1xp2', prod)] + [(k, kkt_exact(sorted(v), s)) for k, v in pts.items()]
        for name, p in items:
            st = exact_stats(p, s)
            sp = spectral(p, s)
            fo = fourier(p, s)
            row = {k: f(v) for k, v in st.items() if k not in ('law_a', 'mu')}
            row.update({'support': len(p), 'law_a': [float(v) for v in st['law_a']], 'mu': [float(v) for v in st['mu']],
                        'C1_exact': str(st['C1']) if len(str(st['C1'])) < 120 else 'sign %+d (exact)' % ((st['C1'] > 0) - (st['C1'] < 0)),
                        'm_minus_T': float(st['m'] - T), 'below_T': st['m'] <= T,
                        'x': float(st['Kuu'] / st['Vh']), 'y': float(st['D'] / (2 * st['Vh']))})
            row.update(sp)
            row.update(fo)
            assert abs(row['A_spectral'] - row['A']) < 1e-10 and abs(row['m_fourier'] - row['m']) < 1e-12
            assert abs(row['trace_KT'] - row['one_over_m_minus_1']) < 1e-8
            rows[name] = row
            print('%-6s %-16s |S|=%3d m-T=%+.3e C1=%+.5f A=%.5f D=%+.5f Vh=%.5f x=%.4f y=%+.4f lam_min=%.2e law=%s'
                  % (s_label, name, len(p), row['m_minus_T'], row['C1'], row['A'], row['D'], row['Vh'], row['x'], row['y'],
                     row['lambda_min_KT'], ' '.join('%.4f' % v for v in row['law_a'])), flush=True)
        out[s_label] = {'m1': str(m1), 'm2': str(m2), 'T': float(T), 'points': rows}
    Path(sys.argv[1] if len(sys.argv) > 1 else 'spectral_profile.json').write_text(json.dumps(out, indent=1) + '\n')
