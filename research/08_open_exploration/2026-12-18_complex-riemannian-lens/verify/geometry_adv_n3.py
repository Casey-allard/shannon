#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-14 .. G-18 (n = 3: the record point p*, its golden degeneration,
the 63-state saddle, the 57-state minimum at 34/55, the 57-state C1 < 0 basin's boundary pin).

Run as: geometry_adv_n3.py <part>, part in {14, 15, 16, 17, 18}; writes geometry_adv_n3_part<part>.json.

Methods (different from the seat's): fraction-free Bareiss leading minors (Sylvester's criterion) instead of LDL^T;
exact Sylvester inertia by symmetric congruence over Q; the limit of the 87-state branch at 1/phi derived EXACTLY by
analytic perturbation theory in Q(sqrt5) (bordered kernel system), not by numerics or rational-function fitting;
an exhaustive enumeration of the 4^6 one-state-per-golden-run deletions plus own multiplicative descents from the
saddle for the 57-state cluster; own n = 2 multistart for the product line.
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import (INVPHI, PHI, QS5, bareiss_leading_minors, c1_exact, inertia, kkt_exact,  # noqa: E402
                              nadj, rank, runs_along, run_states, slacks_exact, solve, states, W_sub, Wentry)

HERE = os.path.dirname(os.path.abspath(__file__))
PART = sys.argv[1] if len(sys.argv) > 1 else '14'
OUT = {}
ST3 = states(3)
IDX3 = {x: i for i, x in enumerate(ST3)}


def dec(i):
    return (i // 49, (i // 7) % 7, i % 7)


S87i = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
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
S87 = [dec(i) for i in S87i]
S57gi = [9, 11, 22, 38, 45, 47, 49, 60, 69, 73, 74, 82, 83, 84, 85, 96, 100, 113, 136, 151, 160, 164, 165, 173, 174, 175, 176, 187,
         189, 204, 209, 211, 227, 238, 240, 255, 257, 262, 267, 271, 272, 274, 278, 279, 291, 293, 301, 306, 318, 320, 321, 325, 327,
         328, 330, 337, 342]
S57g = [dec(i) for i in S57gi]
golden_runs = [r for r in runs_along(S87, 3) if r[2] == 4]
GR = [run_states(c, key, run) for c, key, L, run in golden_runs]


SQ24 = [(1, 0, 5), (1, 0, 6), (1, 1, 5), (1, 1, 6), (1, 3, 1), (1, 4, 1), (2, 3, 1), (2, 3, 3), (2, 4, 1), (2, 4, 3), (3, 0, 5), (3, 0, 6),
        (3, 3, 3), (3, 4, 3), (3, 6, 5), (3, 6, 6), (5, 1, 1), (5, 1, 2), (5, 6, 2), (5, 6, 3), (6, 1, 1), (6, 1, 2), (6, 6, 2), (6, 6, 3)]
S63 = [x for x in S87 if x not in SQ24]


def W_int(S, s, scale):
    return [[int(Wentry(a, b, s) * scale) for b in S] for a in S]


def save(name, obj):
    with open(os.path.join(HERE, 'geometry_adv_n3_part%s.json' % name), 'w') as fh:
        json.dump(obj, fh, indent=1, default=str)


# --------------------------------------------------------------------------------------------------- G-14
if PART == '14':
    s = Fr(3, 5)
    D = 623985576
    p = [Fr(n, D) for n in N87]
    m = Fr(2218112, 77998197)
    Wq = W_sub(S87, s)
    resid = max(abs(sum(Wq[i][j] * p[j] for j in range(87)) - m) for i in range(87))
    sl = slacks_exact(S87, p, m, s, 3)
    minors = bareiss_leading_minors(W_int(S87, s, 125))
    z, pk, mk = kkt_exact(S87, s)
    g14 = {'sum_p_is_1': sum(p) == 1, 'KKT_residual_exact': str(resid), 'm_matches_own_solve': mk == m, 'p_matches_own_solve': pk == p,
           'num_outside': len(sl), 'min_outside_slack': float(min(sl.values())), 'all_outside_slacks_positive': all(v > 0 for v in sl.values()),
           'num_leading_minors': len(minors), 'all_leading_minors_positive': len(minors) == 87 and all(x > 0 for x in minors),
           'min_weight': float(min(p)), 'run_histogram': {}}
    for c, key, L, run in runs_along(S87, 3):
        g14['run_histogram'][L] = g14['run_histogram'].get(L, 0) + 1
    g14['num_golden_4runs'] = len(GR)
    g14['all_ok'] = (g14['sum_p_is_1'] and resid == 0 and g14['m_matches_own_solve'] and g14['p_matches_own_solve']
                     and g14['all_outside_slacks_positive'] and g14['all_leading_minors_positive'] and min(p) > 0)
    print('G-14', g14)
    save('14', {'G-14': g14})

# --------------------------------------------------------------------------------------------------- G-15
if PART == '15':
    s0 = INVPHI
    n = 87
    W0 = W_sub(S87, s0)

    def qpow(b, e):
        out = QS5(1)
        for _ in range(e):
            out = out * b
        return out

    def dW(a, b, order):
        """Taylor coefficient of order 1 or 2 of W_ab(s) = s^k at s = 1/phi (k = number of adjacent coordinates)."""
        if Wentry(a, b, Fr(1, 2)) == 0:
            return QS5(0)
        k = nadj(a, b)
        if k < order:
            return QS5(0)
        binom = 1
        for j in range(order):
            binom = binom * (k - j)
        for j in range(1, order + 1):
            binom //= j
        return QS5(binom) * qpow(s0, k - order)

    W0 = [[QS5.c(e) for e in row] for row in W0]
    W1 = [[dW(a, b, 1) for b in S87] for a in S87]
    W2 = [[dW(a, b, 2) for b in S87] for a in S87]
    # golden vectors on the six 4-runs
    gvec = [QS5(1), -PHI, PHI, QS5(-1)]
    G = []
    for run in GR:
        v = [QS5(0)] * n
        for j, st in enumerate(run):
            v[S87.index(st)] = gvec[j]
        G.append(v)
    W0G_zero = all(all(sum((W0[i][j] * v[j] for j in range(n) if not v[j].iszero()), QS5(0)).iszero() for i in range(n)) for v in G)
    rk = rank(W0)
    print('G-15 rank W_SS(1/phi) =', rk, '; six golden vectors in the kernel:', W0G_zero, flush=True)

    def mat_vec(M, v):
        return [sum((M[i][j] * v[j] for j in range(n) if not v[j].iszero() and not M[i][j].iszero()), QS5(0)) for i in range(n)]

    def dot(u, v):
        return sum((a * b for a, b in zip(u, v) if not a.iszero() and not b.iszero()), QS5(0))

    GtW1G = [[dot(G[a], mat_vec(W1, G[b])) for b in range(6)] for a in range(6)]
    iner6 = inertia(GtW1G)
    print('G-15 inertia of G^T W1 G (eigenvalue derivatives at 1/phi):', iner6, flush=True)
    # bordered system [[W0, G],[G^T, 0]] [y; lam] = [rhs; 0]
    Mb = [W0[i] + [G[k][i] for k in range(6)] for i in range(n)] + [G[k] + [QS5(0)] * 6 for k in range(6)]

    def bordered(rhs):
        sol = solve(Mb, rhs + [QS5(0)] * 6)
        return sol[:n], sol[n:]

    y, lam = bordered([QS5(1)] * n)
    assert all(l.iszero() for l in lam)
    c = solve(GtW1G, [-dot(G[a], mat_vec(W1, y)) for a in range(6)])
    z0 = [y[i] + sum((c[a] * G[a][i] for a in range(6)), QS5(0)) for i in range(n)]
    tot0 = sum(z0[1:], z0[0])
    zero_idx = [i for i in range(n) if z0[i].iszero()]
    zeros = [S87[i] for i in zero_idx]
    neg = [S87[i] for i in range(n) if z0[i].sign() < 0]
    print('G-15 limit weights: zeros', len(zeros), 'negative', len(neg), 'm0 =', float(1 / tot0), flush=True)
    # first-order term z1: W0 z1 = -W1 z0 (rhs perp ker), z1 = y1 + G c1 with G^T (W1 z1 + W2 z0) = 0
    rhs1 = [-x for x in mat_vec(W1, z0)]
    y1, lam1 = bordered(rhs1)
    assert all(l.iszero() for l in lam1)
    W1y1 = mat_vec(W1, y1)
    W2z0 = mat_vec(W2, z0)
    c1 = solve(GtW1G, [-(dot(G[a], W1y1) + dot(G[a], W2z0)) for a in range(6)])
    z1 = [y1[i] + sum((c1[a] * G[a][i] for a in range(6)), QS5(0)) for i in range(n)]
    lin = {str(S87[i]): float(z1[i]) for i in zero_idx}

    # squares: 24 zeros = six disjoint 2x2 squares (two coordinates vary over adjacent pairs, the third fixed)
    def is_square(block):
        for fixed in range(3):
            vals = set(x[fixed] for x in block)
            if len(vals) != 1:
                continue
            others = [k for k in range(3) if k != fixed]
            A = sorted(set(x[others[0]] for x in block))
            B = sorted(set(x[others[1]] for x in block))
            if len(A) == 2 and len(B) == 2 and (A[1] - A[0]) % 7 in (1, 6) and (B[1] - B[0]) % 7 in (1, 6) and len(block) == 4:
                return True
        return False

    remaining = set(zeros)
    squares = []
    for x in sorted(zeros):
        if x not in remaining:
            continue
        found = None
        for fixed in range(3):
            o = [k for k in range(3) if k != fixed]
            for d1 in (1, -1):
                for d2 in (1, -1):
                    blk = set()
                    for e1 in (0, d1):
                        for e2 in (0, d2):
                            y_ = list(x)
                            y_[o[0]] = (y_[o[0]] + e1) % 7
                            y_[o[1]] = (y_[o[1]] + e2) % 7
                            blk.add(tuple(y_))
                    if blk <= remaining and is_square(blk):
                        found = blk
                        break
                if found:
                    break
            if found:
                break
        if found:
            squares.append(sorted(found))
            remaining -= found
    on_golden = [x for x in zeros if any(x in run for run in GR)]
    same_as_complex_seat_list = set(zeros) == set(SQ24)
    S63 = [x for x in S87 if x not in zeros]
    g15 = {'rank_W_SS_at_inv_phi': rk, 'golden_vectors_in_kernel': W0G_zero, 'kernel_dim': n - rk,
           'inertia_GtW1G': list(iner6), 'all_six_eigenvalues_vanish_linearly_with_negative_slope': iner6 == (0, 6, 0),
           'num_zero_limit_weights': len(zeros), 'zero_limit_weights': zeros, 'negative_limit_weights': neg,
           'six_disjoint_squares': len(squares) == 6 and not remaining, 'squares': squares, 'zeros_on_golden_runs': on_golden,
           'first_order_coefficients_at_zeros': lin, 'all_first_order_nonzero_negative': all(v < 0 for v in lin.values()),
           'm_limit': float(1 / tot0), 'zeros_equal_complex_seat_SQ24': same_as_complex_seat_list, 'S63_contains_all_golden_runs': all(x in S63 for run in GR for x in run), 'S63_size': len(S63)}
    # numeric cross-check: exact rational solves just below 1/phi
    chk = []
    for s in (Fr(377, 610), Fr(987, 1597)):
        zz, pp, mm = kkt_exact(S87, s)
        delta = float(s) - float(INVPHI)
        chk.append({'s': str(s), 'delta': delta, 'max_rel_err_zeros_vs_z1*delta': max(abs(float(zz[i]) - float(z1[i]) * delta) / abs(float(z1[i]) * delta) for i in zero_idx),
                    'max_abs_err_others_vs_z0': max(abs(float(zz[i]) - float(z0[i])) for i in range(n) if i not in zero_idx),
                    'min_weight': float(min(pp))})
    g15['rational_crosscheck'] = chk
    g15['all_ok'] = (rk == 81 and W0G_zero and iner6 == (0, 6, 0) and len(zeros) == 24 and not neg and g15['six_disjoint_squares']
                     and not on_golden and g15['all_first_order_nonzero_negative'] and g15['S63_contains_all_golden_runs'] and len(S63) == 63)
    print('G-15', {k: v for k, v in g15.items() if k not in ('zero_limit_weights', 'first_order_coefficients_at_zeros')})
    save('15', {'G-15': g15})

# --------------------------------------------------------------------------------------------------- G-16
if PART == '16':
    g16 = {}
    ok = True
    for s in (Fr(34, 55), Fr(31, 50), Fr(5, 8), Fr(63, 100)):
        z, p, m = kkt_exact(S63, s)
        sl = slacks_exact(S63, p, m, s, 3)
        iner = inertia(W_sub(S63, s))
        rec = {'m': float(m), 'min_weight': float(min(p)), 'min_slack': float(min(sl.values())), 'W_SS_inertia': list(iner),
               'n_minus_KT_by_G7': iner[1], 'negative_slacks': sum(1 for v in sl.values() if v < 0), 'contains_golden_runs': all(x in S63 for r in GR for x in r)}
        if s == Fr(34, 55):
            C1, parts = c1_exact(S63, p, m, s)
            rec['m_exact'] = str(m)
            rec['C1'] = float(C1)
        g16[str(s)] = rec
        ok &= min(p) > 0 and min(sl.values()) >= 0 and iner == (57, 6, 0)
        print('G-16 s=%s' % s, rec, flush=True)
    g16['all_ok'] = ok and g16['34/55']['m_exact'] == '20592591892231129/716335514811292115' and abs(g16['34/55']['C1'] - 0.345061) < 5e-7
    save('16', {'G-16': g16})


# --------------------------------------------------------------------------------------------------- G-17
def global_min_multistart(W, rng, starts=600, iters=4000, eta=8.0):
    N = W.shape[0]
    P = np.vstack([rng.dirichlet(np.full(N, a)) for a in rng.choice([0.05, 0.2, 1.0], size=starts)])
    for _ in range(iters):
        Gm = P @ W
        f = np.einsum('ij,ij->i', P, Gm)
        P = P * np.exp(-eta * (Gm - f[:, None]))
        P /= P.sum(axis=1, keepdims=True)
    best = None
    for p in P:
        r = polish(W, p)
        if r and (best is None or r[0] < best[0] - 1e-15):
            best = r
    return best


def polish(W, p, tol_in=1e-9):
    S = set(np.flatnonzero(p > tol_in).tolist())
    for _ in range(2000):
        idx = sorted(S)
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        if z.min() <= 0:
            S.discard(idx[int(np.argmin(z))])
            continue
        q = np.zeros(W.shape[0])
        q[idx] = z / z.sum()
        m = 1 / z.sum()
        sl = W @ q - m
        sl[idx] = np.inf
        j = int(np.argmin(sl))
        if sl[j] < -1e-13:
            S.add(j)
            continue
        if np.linalg.eigvalsh(W[np.ix_(idx, idx)])[0] <= 1e-12:
            return None
        return m, tuple(idx)
    return None


A7 = np.array([[1.0 if (i - j) % 7 in (1, 6) else 0.0 for j in range(7)] for i in range(7)])


def W3f(s):
    W1 = np.eye(7) + s * A7
    return np.kron(np.kron(W1, W1), W1)


if PART == '17':
    rng = np.random.default_rng(55)
    s = Fr(34, 55)
    sf = 34 / 55
    g17 = {}
    g17['S57_subset_S63'] = set(S57g) <= set(S63)
    dropped = sorted(set(S63) - set(S57g))
    g17['dropped'] = dropped
    g17['one_per_golden_run'] = sorted(sum(1 for x in dropped if x in run) for run in GR) == [1] * 6 and len(dropped) == 6
    g17['dropped_positions_in_runs'] = [[run.index(x) for x in dropped if x in run] for run in GR]
    z, p, m = kkt_exact(S57g, s)
    sl = slacks_exact(S57g, p, m, s, 3)
    minors = bareiss_leading_minors(W_int(S57g, s, 55 ** 3))
    C1, parts = c1_exact(S57g, p, m, s)
    g17.update({'m_exact': str(m), 'm_matches_claim': m == Fr(5507513210011, 191586074692955), 'min_weight': float(min(p)),
                'min_slack': float(min(sl.values())), 'all_slacks_positive': all(v > 0 for v in sl.values()),
                'all_leading_minors_positive': len(minors) == 57 and all(x > 0 for x in minors),
                'C1_exact_float': float(C1), 'C1_positive': C1 > 0, 'max_axis_run': max(r[2] for r in runs_along(S57g, 3))})
    print('G-17 exact:', g17, flush=True)
    # product line m1 m2 at 34/55: m1 = 89/288 exactly (n = 1, s > 1/phi); m2 by own multistart
    m1 = (s + 1) / (2 * (s + 2))
    W2 = np.kron(np.eye(7) + sf * A7, np.eye(7) + sf * A7)
    m2, S2 = global_min_multistart(W2, rng)
    ST2 = states(2)
    S2t = [ST2[i] for i in S2]
    z2, p2, m2e = kkt_exact(S2t, s)
    sl2 = slacks_exact(S2t, p2, m2e, s, 2)
    g17['m1'] = str(m1)
    g17['m2_multistart'] = m2
    g17['m2_support_size'] = len(S2)
    g17['m2_exact_on_that_support'] = float(m2e)
    g17['m2_support_exact_KKT_valid'] = min(p2) > 0 and min(sl2.values()) >= 0
    g17['below_product_line_abs'] = float(m1 * m2e - m)
    g17['below_product_line_rel'] = float((m1 * m2e - m) / (m1 * m2e))
    print('G-17 product line: m1 = %s, m2 = %.12f (|S| = %d), m1 m2 - m = %.4e (relative %.4e)' % (m1, float(m2e), len(S2), g17['below_product_line_abs'], g17['below_product_line_rel']), flush=True)
    # cluster: all 4^6 deletions of one state per golden run from S63, float KKT, validity check
    W3 = W3f(sf)
    idx63 = [IDX3[x] for x in S63]
    combos = []
    for choice in itertools.product(range(4), repeat=6):
        drop = {IDX3[GR[k][choice[k]]] for k in range(6)}
        idx = [i for i in idx63 if i not in drop]
        Wss = W3[np.ix_(idx, idx)]
        zz = np.linalg.solve(Wss, np.ones(len(idx)))
        if zz.min() <= 0:
            continue
        q = np.zeros(343)
        q[idx] = zz / zz.sum()
        mm = 1 / zz.sum()
        slk = W3 @ q - mm
        slk[idx] = np.inf
        if slk.min() < -1e-14:
            continue
        lmin = np.linalg.eigvalsh(Wss)[0]
        if lmin <= 1e-12:
            continue
        combos.append((mm, tuple(idx), choice, float(slk.min())))
    combos.sort()
    g17['valid_deletion_minima'] = len(combos)
    six = []
    for mm, idx, choice, msl in combos[:6]:
        St = [ST3[i] for i in idx]
        zz, pp, mmx = kkt_exact(St, s)
        c1v, _ = c1_exact(St, pp, mmx, s)
        six.append({'m': float(mmx), 'C1': float(c1v), 'positions_dropped': list(choice), 'min_slack': msl})
    g17['six_lowest_deletion_minima'] = six
    print('G-17 cluster (exhaustive one-per-run deletions, %d valid strict local minima): six lowest' % len(combos), six, flush=True)
    # active-set descents: from every deletion of one state per golden run (4^6 starts, valid or not), the active-set
    # iteration (drop most negative weight / add most negative slack) is run to a KKT point and kept if W_SS > 0 and
    # all slacks >= 0; done at s = 34/55 and s = 5/8.  C1 exact for the distinct values.
    def polish_support(W, S):
        S = set(S)
        for _ in range(3000):
            idx = sorted(S)
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
            if z.sum() <= 0:
                return None
            if z.min() <= 0:
                S.discard(idx[int(np.argmin(z))])
                continue
            q = np.zeros(343)
            q[idx] = z / z.sum()
            mm = 1 / z.sum()
            sl = W @ q - mm
            sl[idx] = np.inf
            j = int(np.argmin(sl))
            if sl[j] < -1e-13:
                S.add(j)
                continue
            if np.linalg.eigvalsh(W[np.ix_(idx, idx)])[0] <= 1e-12:
                return None
            return mm, tuple(idx)
        return None

    clusters = {}
    for sv, sx in ((Fr(34, 55), 34 / 55), (Fr(5, 8), 0.625)):
        Wc = W3f(sx)
        z63, p63, m63 = kkt_exact(S63, sv)
        found = {}
        for choice in itertools.product(range(4), repeat=6):
            drop = {IDX3[GR[k][choice[k]]] for k in range(6)}
            r = polish_support(Wc, [i for i in idx63 if i not in drop])
            if r:
                found[r[1]] = r[0]
        vals = sorted(set(round(v, 15) for v in found.values()))
        rows = []
        for v in vals[:7]:
            sup = next(k for k, mv in found.items() if round(mv, 15) == v)
            St = [ST3[i] for i in sup]
            zz, pp, mmx = kkt_exact(St, sv)
            c1v, _ = c1_exact(St, pp, mmx, sv)
            rows.append({'m': float(mmx), 'size': len(St), 'C1': float(c1v), 'saddle_minus_m': float(m63 - mmx),
                         'copies': sum(1 for mv in found.values() if round(mv, 15) == v)})
        clusters[str(sv)] = {'distinct_local_minima': len(vals), 'supports_found': len(found), 'lowest_distinct': rows,
                             'all_sizes': sorted(set(len(k) for k in found))}
        print('G-17 active-set descents at s = %s: %d distinct values, sizes %s; lowest distinct:' % (sv, len(vals), clusters[str(sv)]['all_sizes']), flush=True)
        for row in rows:
            print('      ', row, flush=True)
    g17['descent_clusters'] = clusters
    low = clusters['34/55']['lowest_distinct']
    g17['descent_lowest_is_claimed_minimum'] = abs(low[0]['m'] - float(m)) < 1e-15
    rest = [r['C1'] for key in clusters for r in clusters[key]['lowest_distinct'][1:6]]
    g17['rest_C1_range_(next five distinct at both s)'] = [min(rest), max(rest)]
    g17['all_ok'] = (g17['S57_subset_S63'] and g17['one_per_golden_run'] and g17['m_matches_claim'] and g17['all_slacks_positive']
                     and g17['all_leading_minors_positive'] and g17['C1_positive'] and abs(g17['C1_exact_float'] - 0.283967668) < 1e-9
                     and abs(g17['below_product_line_abs'] - 3.17e-4) < 0.01e-4)
    save('17', {'G-17': g17})

# --------------------------------------------------------------------------------------------------- G-18
if PART == '18':
    S62i = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
            142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
            280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]

    def track(W, S):
        S = set(S)
        for _ in range(1000):
            idx = sorted(S)
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
            if z.min() < -1e-13:
                S.discard(idx[int(np.argmin(z))])
                continue
            q = np.zeros(343)
            q[idx] = np.maximum(z, 0) / z.sum()
            sl = W @ q - 1 / z.sum()
            sl[idx] = np.inf
            if sl.min() < -1e-12:
                S.add(int(np.argmin(sl)))
                continue
            return idx
        raise RuntimeError

    S = S62i
    hist = []
    for k in range(8):                                   # s = 0.6, 0.6025, ..., 0.6175
        sv = 0.6 + 0.0025 * k
        S = track(W3f(sv), S)
        hist.append((round(sv, 4), len(S)))
    S57 = [dec(i) for i in S]
    y = (5, 4, 4)
    run = [(5, 4, 2), (5, 4, 3), (5, 4, 4), (5, 4, 5)]
    gvec = [QS5(1), -PHI, PHI, QS5(-1)]
    T = S57 + [y]
    Wg = [sum((Wentry(x, r, INVPHI) * gv for r, gv in zip(run, gvec)), QS5(0)) for x in T]
    z, p, m = kkt_exact(S57, INVPHI)
    sl = slacks_exact(S57, p, m, INVPHI, 3)
    zero_sl = [x for x, v in sl.items() if v.iszero()]
    g18 = {'tracking_history': hist, 'basin_size': len(S57), 'y_not_in_basin': y not in S57,
           'run_other_states_in_basin': all(x in S57 for x in run if x != y),
           'W_on_S57+y_annihilates_golden_vector_exactly': all(v.iszero() for v in Wg),
           'golden_vector_sum_zero': sum(gvec[1:], gvec[0]).iszero(),
           'weights_positive_at_inv_phi': all(v.sign() > 0 for v in p),
           'zero_slack_states_at_inv_phi': zero_sl, 'negative_slacks': [x for x, v in sl.items() if v.sign() < 0],
           'min_other_slack': min(float(v) for x, v in sl.items() if not v.iszero())}
    # C1 of the basin at 0.615 (float, informative only)
    g18['all_ok'] = (len(S57) == 57 and g18['y_not_in_basin'] and g18['run_other_states_in_basin'] and g18['W_on_S57+y_annihilates_golden_vector_exactly']
                     and g18['golden_vector_sum_zero'] and g18['weights_positive_at_inv_phi'] and zero_sl == [y] and not g18['negative_slacks'])
    print('G-18', g18)
    save('18', {'G-18': g18, 'S57_basin_indices': [IDX3[x] for x in S57]})
