#!/usr/bin/env python3
"""GEOMETRY seat, item 2: the space-like support theorem and its consequences, tested on n = 1, the n = 2 branch S20,
and the n = 3 record point p*.

Theorem B (proved in seats/geometry.md): at a KKT point p of min p^T W p over the simplex (support S, W_SS p_S = m 1,
m > 0, p_S > 0), inertia(W_SS) = (1,0,0) + inertia(K_T); at a local minimiser W_SS is positive semidefinite.
Pin lemma: if W_SS (or W on S + {y}) has a null vector g, then 1^T g = 0 is forced (resp. slack_y = 0).
Consequences tested here:
  A. n = 1 exact enumeration: global minimisers, their number/topology, W_SS PSD, run lengths <= floor(pi/theta(s)) - 1.
  B. the minimiser set at s = u1 is the regular heptagon in the chi_3 complex line; its vertices are the 5-state optima
     (exact in Q(cos 2pi/7)); C5 analogue (pentagon) at 1/phi.
  C. null vectors of the path Grams at their thresholds: zero sum exactly for even paths (pins), nonzero for odd paths.
  D. boundary pin: the n = 1 four-state optimum has zero slack at s = 1/phi exactly; the 57-state C1 < 0 basin's zero
     slack at (5,4,4) at 1/phi comes from a golden null vector on S57 + {(5,4,4)} (exact in Q(sqrt5)).
  E. C9 and C11 at n = 1: the optimal support changes exactly at the even-path thresholds 1/(2cos(pi/(k+1))).
  F. n = 2 branch S20: inertia identity, PSD support, runs.
  G. n = 3 p* at s = 3/5: W_SS positive definite exactly (LDL^T over Q), hence K_T > 0 exactly; near 1/phi six
     eigenvalues of K_T vanish linearly with golden null vectors; runs.
  H. p*'s branch followed down to 0.556 and back up: 5-runs appear only below 1/sqrt3 and are dropped strictly before it.
"""
import itertools
import json
import math
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

OUT = Path(__file__).with_suffix('.json')
res = {}
PHI_INV = (5 ** 0.5 - 1) / 2
U1 = 1 / (2 * math.cos(math.pi / 7))
SQ3I = 3 ** -0.5


def states(n, q=7):
    return list(itertools.product(range(q), repeat=n))


def Wnum(s, n, q=7):
    A = np.zeros((q, q))
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
    W1 = np.eye(q) + s * A
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def kkt_active(W, S, maxit=2000):
    """Active-set KKT refinement (own implementation): returns (p, m, support tuple) or None."""
    S = set(S)
    N = len(W)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        ps = z / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        p = np.zeros(N)
        p[idx] = np.maximum(ps, 0)
        m = 1 / z.sum()
        sl = W @ p - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return p, m, tuple(idx.tolist())
    return None


def KT_eigs(p, W):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    m = p @ W @ p
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / m
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])


def inertia(ev, tol):
    return int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum())


def runs(S, n, q=7):
    """Maximal cyclic runs of consecutive values along each axis inside S (S: set of tuples). Returns list of
    (axis, fixed_other_coords, start, length); length q means the whole line."""
    out = []
    for ax in range(n):
        lines = {}
        for x in S:
            key = x[:ax] + x[ax + 1:]
            lines.setdefault(key, set()).add(x[ax])
        for key, vals in lines.items():
            if len(vals) == q:
                out.append((ax, key, 0, q))
                continue
            for v in vals:
                if (v - 1) % q not in vals:          # start of a run
                    L = 0
                    while (v + L) % q in vals:
                        L += 1
                    out.append((ax, key, v, L))
    return out


def L_allowed(s):
    """largest k with s <= 1/(2cos(pi/(k+1))): k + 1 <= pi/theta(s), cos theta = 1/(2s)."""
    if s <= 0.5:
        return 10 ** 9
    return math.floor(math.pi / math.acos(1 / (2 * s)) + 1e-12) - 1


# ------------------------------------------------------------------ A. n = 1 exact enumeration
def exact_n1(sv, q=7):
    t = sp.Rational(sv)
    best, sols = None, []
    for r in range(1, q + 1):
        for S in itertools.combinations(range(q), r):
            M = sp.Matrix(r, r, lambda i, j: 1 if i == j else (t if (S[i] - S[j]) % q in (1, q - 1) else 0))
            if M.det() == 0:
                continue
            z = M.LUsolve(sp.ones(r, 1))
            tot = sum(z)
            if tot <= 0 or any(v <= 0 for v in z):
                continue
            p = [sp.Integer(0)] * q
            for i, x in enumerate(S):
                p[x] = z[i] / tot
            m = 1 / tot
            Wp = [sum(p[y] * (1 if y == x else (t if (x - y) % q in (1, q - 1) else 0)) for y in range(q)) for x in range(q)]
            slack = [Wp[x] - m for x in range(q) if x not in S]
            if any(v < 0 for v in slack):
                continue
            sols.append((m, S, p, slack, M))
    mmin = min(sv_[0] for sv_ in sols)
    return mmin, [x for x in sols if x[0] == mmin]


resA = []
for sv in ('14/25', '29/50', '3/5', '8/13', '13/21', '31/50', '13/20', '7/10', '4/5', '9/10', '19/20'):
    mmin, mins = exact_n1(sv)
    sf = float(sp.Rational(sv))
    rows = []
    for m, S, p, slack, M in mins:
        psd = M.is_positive_definite
        pf = np.array([float(v) for v in p])
        ev = KT_eigs(pf, Wnum(sf, 1))
        rl = max(L for (_, _, _, L) in runs({(x,) for x in S}, 1))
        rows.append({'support': S, 'W_SS_pos_def_exact': bool(psd), 'min_slack': float(min(slack)) if slack else None,
                     'KT_min': float(ev.min()), 'max_run': rl})
    supp_types = sorted({tuple(sorted(L for (_, _, _, L) in runs({(x,) for x in r['support']}, 1))) for r in rows})
    entry = {'s': sv, 'm1': str(mmin), 'num_global_minimisers': len(mins), 'support_run_types': supp_types,
             'all_W_SS_pos_def': all(r['W_SS_pos_def_exact'] for r in rows), 'all_slack_positive': all(r['min_slack'] > 0 for r in rows),
             'all_KT_positive': all(r['KT_min'] > 0 for r in rows), 'max_run': max(r['max_run'] for r in rows),
             'L_allowed': L_allowed(sf)}
    resA.append(entry)
    print('n=1 s=%-6s m1=%-14s #min=%d run types=%s W_SS>0:%s slacks>0:%s K_T>0:%s max run %d <= L(s)=%d' %
          (sv, entry['m1'], len(mins), supp_types, entry['all_W_SS_pos_def'], entry['all_slack_positive'],
           entry['all_KT_positive'], entry['max_run'], entry['L_allowed']))
    assert entry['all_W_SS_pos_def'] and entry['max_run'] <= entry['L_allowed']
res['A_n1_exact'] = resA

# ------------------------------------------------------------------ B. heptagon at u1 (exact in Q(cos 2pi/7))
K = sp.QQ.algebraic_field(sp.cos(2 * sp.pi / 7))
cK = K.from_sympy(sp.cos(2 * sp.pi / 7))
cos6 = 4 * cK ** 3 - 3 * cK
u1K = -K.one / (2 * cos6)
S5 = (0, 1, 2, 3, 5)


def wK(i, j, t, q=7):
    return K.one if i == j else (t if (i - j) % q in (1, q - 1) else K.zero)


Mss = DomainMatrix([[wK(i, j, u1K) for j in S5] for i in S5], (5, 5), K)
z = [r[0] for r in Mss.lu_solve(DomainMatrix([[K.one] for _ in S5], (5, 1), K)).to_list()]
tot = sum(z, K.zero)
p = [K.zero] * 7
for i, x in enumerate(S5):
    p[x] = z[i] / tot
dev = [p[x] - K.one / 7 for x in range(7)]
Wdev = [sum((wK(x, y, u1K) * dev[y] for y in range(7)), K.zero) for x in range(7)]
f = sum((p[x] * wK(x, y, u1K) * p[y] for x in range(7) for y in range(7)), K.zero)
in_kernel = all(v == K.zero for v in Wdev)
f_is_uniform_value = (f == (1 + 2 * u1K) / 7)
pf = np.array([float(K.to_sympy(v)) for v in p])
phat = np.array([sum(pf[x] * np.exp(-2j * np.pi * k * x / 7) for x in range(7)) for k in range(7)])
res['B_heptagon'] = {'p_vertex': pf.tolist(), 'p_minus_uniform_in_ker_W_u1_exact': in_kernel,
                     'f_equals_(1+2u1)/7_exact': f_is_uniform_value, '|phat(1)|': abs(phat[1]), '|phat(2)|': abs(phat[2]),
                     '|phat(3)|': abs(phat[3]), 'u1': U1}
print('B. s=u1: 5-state optimum p on {0,1,2,3,5}: p - uniform in ker(I+u1 A) exactly: %s; f(p) = (1+2u1)/7 exactly: %s;'
      ' |phat(1)|=%.1e |phat(2)|=%.1e |phat(3)|=%.12f (heptagon circumradius u1=%.12f)' %
      (in_kernel, f_is_uniform_value, abs(phat[1]), abs(phat[2]), abs(phat[3]), U1))
assert in_kernel and f_is_uniform_value and abs(abs(phat[3]) - U1) < 1e-12
# the heptagon {w : 1/7(1 + 2 Re(w w^{3x})) >= 0}: vertices = points with two zero coordinates at distance 2
verts = []
for x0 in range(7):
    # zero coordinates x0 and x0+2 (distance 2 in C7): solve Re(w omega^{3x}) = -1/2 for x in {x0, x0+2}
    a = np.array([[np.cos(6 * np.pi * x / 7), -np.sin(6 * np.pi * x / 7)] for x in (x0, (x0 + 2) % 7)])
    w = np.linalg.solve(a, [-0.5, -0.5])
    pv = (1 + 2 * (w[0] * np.cos(6 * np.pi * np.arange(7) / 7) - w[1] * np.sin(6 * np.pi * np.arange(7) / 7))) / 7
    verts.append(pv)
match = min(np.abs(v - pf).max() for v in verts)
res['B_heptagon']['vertex_match_error'] = float(match)
print('   heptagon vertex (zeros at a distance-2 pair) equals the 5-state optimum to %.1e' % match)
# C5 analogue at 1/phi: 3-state optimum on {1,2,4} is a vertex of the pentagon in the chi_2 plane
KQ5 = sp.QQ.algebraic_field(sp.sqrt(5))
pinv = KQ5.from_sympy((sp.sqrt(5) - 1) / 2)
S3 = (1, 2, 4)
M5 = DomainMatrix([[KQ5.one if i == j else (pinv if (i - j) % 5 in (1, 4) else KQ5.zero) for j in S3] for i in S3], (3, 3), KQ5)
z5 = [r[0] for r in M5.lu_solve(DomainMatrix([[KQ5.one] for _ in S3], (3, 1), KQ5)).to_list()]
t5 = sum(z5, KQ5.zero)
p5 = [KQ5.zero] * 5
for i, x in enumerate(S3):
    p5[x] = z5[i] / t5
d5 = [p5[x] - KQ5.one / 5 for x in range(5)]
ker5 = all(sum(((KQ5.one if x == y else (pinv if (x - y) % 5 in (1, 4) else KQ5.zero)) * d5[y] for y in range(5)), KQ5.zero) == KQ5.zero
           for x in range(5))
res['B_pentagon_C5'] = {'p_minus_uniform_in_ker_exact': ker5}
print('   C5 at 1/phi: 3-state optimum on {1,2,4} minus uniform lies in ker(I + A/phi) exactly:', ker5)
assert ker5

# ------------------------------------------------------------------ C. null vectors of path Grams: zero sum iff even
import mpmath as mpm
mpm.mp.dps = 50
x = sp.symbols('x')
resC = []
for k in range(2, 11):
    if k <= 6:      # exact: residual entries and the sum have minimal polynomial x
        sk = 1 / (2 * sp.cos(sp.pi / (k + 1)))
        g = [sp.sin(sp.pi * j * k / (k + 1)) for j in range(1, k + 1)]
        Mk = sp.Matrix(k, k, lambda i, j: 1 if i == j else (sk if abs(i - j) == 1 else 0))
        is_null = all(sp.minimal_polynomial(v, x) == x for v in (Mk * sp.Matrix(g)))
        zero_sum = sp.minimal_polynomial(sum(g), x) == x
        gsum, how = float(sum(g)), 'exact'
    else:           # 50-digit numerics
        sk = 1 / (2 * mpm.cos(mpm.pi / (k + 1)))
        g = [mpm.sin(mpm.pi * j * k / (k + 1)) for j in range(1, k + 1)]
        r_ = [g[i] + sk * ((g[i - 1] if i > 0 else 0) + (g[i + 1] if i < k - 1 else 0)) for i in range(k)]
        is_null = max(abs(v) for v in r_) < mpm.mpf(10) ** -45
        zero_sum = abs(sum(g)) < mpm.mpf(10) ** -45
        gsum, how = float(sum(g)), '50-digit'
    resC.append({'k': k, 's_k': float(sk), 'null_vector_ok': bool(is_null), 'sum_zero': bool(zero_sum), 'sum': gsum, 'check': how})
    print('C. path P%d: threshold s_k = %.10f, null vector sin(pi j k/(k+1)) (%s): %s, sum = %.6f -> %s' %
          (k, float(sk), how, is_null, gsum, 'zero (pin possible)' if zero_sum else 'nonzero (no pin: run must break before s_k)'))
    assert is_null and zero_sum == (k % 2 == 0)
res['C_path_null_vectors'] = resC

# ------------------------------------------------------------------ D. boundary pins (exact in Q(sqrt5))
S4 = (0, 1, 3, 5)
M4 = DomainMatrix([[KQ5.one if i == j else (pinv if (i - j) % 7 in (1, 6) else KQ5.zero) for j in S4] for i in S4], (4, 4), KQ5)
z4 = [r[0] for r in M4.lu_solve(DomainMatrix([[KQ5.one] for _ in S4], (4, 1), KQ5)).to_list()]
t4 = sum(z4, KQ5.zero)
p4 = {xx: z4[i] / t4 for i, xx in enumerate(S4)}
m4 = KQ5.one / t4
sl = {y: sum(((KQ5.one if y == xx else (pinv if (y - xx) % 7 in (1, 6) else KQ5.zero)) * v for xx, v in p4.items()), KQ5.zero) - m4
      for y in range(7) if y not in S4}
res['D_n1_four_state_slacks_at_1/phi'] = {str(y): float(KQ5.to_sympy(v)) for y, v in sl.items()}
print('D. n=1 four-state optimum on {0,1,3,5} at s=1/phi: slacks', {y: round(float(KQ5.to_sympy(v)), 12) for y, v in sl.items()},
      '-> slack at 2 (completes the 4-run 0-1-2-3) is exactly zero:', sl[2] == KQ5.zero)
assert sl[2] == KQ5.zero
# the golden segment: from the 4-state point q along g = (1,-phi,phi,-1) on {0,1,2,3}; f is constant (exact)
phK = KQ5.from_sympy((1 + sp.sqrt(5)) / 2)
qv = [p4.get(i, KQ5.zero) for i in range(7)]
gv = [KQ5.one, -phK, phK, -KQ5.one, KQ5.zero, KQ5.zero, KQ5.zero]
fK = lambda v: sum((v[i] * (KQ5.one if i == j else (pinv if (i - j) % 7 in (1, 6) else KQ5.zero)) * v[j] for i in range(7) for j in range(7)), KQ5.zero)
t1 = qv[1] / phK
endp = [qv[i] + t1 * gv[i] for i in range(7)]
midp = [qv[i] + t1 / 2 * gv[i] for i in range(7)]
seg_ok = fK(qv) == fK(midp) == fK(endp) and all(float(KQ5.to_sympy(v)) >= 0 for v in endp)
res['D_golden_segment_n1'] = {'f_constant_exact': seg_ok, 'endpoint_support': [i for i in range(7) if endp[i] != KQ5.zero],
                              'midpoint_support': [i for i in range(7) if midp[i] != KQ5.zero]}
print('   golden segment at 1/phi (exact): f constant from the 4-state point {0,1,3,5} through the 5-state point %s to %s: %s' %
      (res['D_golden_segment_n1']['midpoint_support'], res['D_golden_segment_n1']['endpoint_support'], seg_ok))
assert seg_ok
# 57-state basin: reconstruct S57 exactly as in ../../2026-12-18_subproduct-c1-conjecture/checks/golden_check.py
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
X3 = states(3)
St = tuple(S62)
for sv in np.arange(0.6, 0.61751, 0.0025):
    St = kkt_active(Wnum(sv, 3), St)[2]
S57 = list(St)
y = X3.index((5, 4, 4))
Sp = set(X3[i] for i in S57) | {(5, 4, 4)}
four_runs_through_y = [r for r in runs(Sp, 3) if r[3] >= 4 and any(
    tuple(list(r[1][:r[0]]) + [(r[2] + t) % 7] + list(r[1][r[0]:])) == (5, 4, 4) for t in range(r[3]))]
print('   S57 has %d states; maximal runs of S57+{(5,4,4)} through (5,4,4):' % len(S57), four_runs_through_y)
golden_ok = []
for (ax, key, start, L) in four_runs_through_y:
    for off in range(L - 3):
        run = [tuple(list(key[:ax]) + [(start + off + t) % 7] + list(key[ax:])) for t in range(4)]
        if (5, 4, 4) not in run:
            continue
        idxs = [X3.index(r) for r in run]
        gcoef = [KQ5.one, -KQ5.from_sympy((1 + sp.sqrt(5)) / 2), KQ5.from_sympy((1 + sp.sqrt(5)) / 2), -KQ5.one]
        Spi = sorted(S57 + [y])

        def w3(i, j):
            a = 0
            for u, v in zip(X3[i], X3[j]):
                d = (u - v) % 7
                if d in (1, 6):
                    a += 1
                elif d:
                    return KQ5.zero
            return pinv ** a
        Wg = [sum((w3(i, j) * c for j, c in zip(idxs, gcoef)), KQ5.zero) for i in Spi]
        golden_ok.append({'run': run, 'W_{S57+y} g == 0 exactly': all(v == KQ5.zero for v in Wg)})
        print('   golden vector on run', run, ': W restricted to S57+{(5,4,4)} annihilates it exactly:', all(v == KQ5.zero for v in Wg))
res['D_S57_boundary_pin'] = {'S57_size': len(S57), 'runs_through_544': [list(map(str, r)) for r in four_runs_through_y],
                             'golden_checks': [{'run': [list(t) for t in g['run']], 'null': g['W_{S57+y} g == 0 exactly']} for g in golden_ok]}
assert any(g['W_{S57+y} g == 0 exactly'] for g in golden_ok)


# ------------------------------------------------------------------ E. C9 and C11 at n = 1: transitions at even thresholds
def n1_best(sv, q):
    W = Wnum(sv, 1, q)
    best = (np.inf, None)
    for r in range(1, q + 1):
        for S in itertools.combinations(range(q), r):
            idx = list(S)
            Ws = W[np.ix_(idx, idx)]
            if abs(np.linalg.det(Ws)) < 1e-12:
                continue
            zz = np.linalg.solve(Ws, np.ones(r))
            if zz.min() <= 1e-14:
                continue
            m = 1 / zz.sum()
            pp = np.zeros(q)
            pp[idx] = zz * m
            if (W @ pp - m).min() < -1e-12:
                continue
            if m < best[0] - 1e-13:
                best = (m, S)
    return best


def rtype(S, q):
    return tuple(sorted(L for (_, _, _, L) in runs({(v,) for v in S}, 1, q)))


resE = {}
for q in (9, 11):
    u1q = 1 / (2 * math.cos(math.pi / q))
    grid = np.linspace(u1q + 1e-4, 0.9999, 250)
    types = [rtype(n1_best(sv, q)[1], q) for sv in grid]
    trans = []
    for i in range(len(grid) - 1):
        if types[i] != types[i + 1]:
            lo, hi, tlo = grid[i], grid[i + 1], types[i]
            for _ in range(60):
                mid = (lo + hi) / 2
                if rtype(n1_best(mid, q)[1], q) == tlo:
                    lo = mid
                else:
                    hi = mid
            trans.append({'s': (lo + hi) / 2, 'from': types[i], 'to': types[i + 1]})
    even = {k: 1 / (2 * math.cos(math.pi / (k + 1))) for k in range(2, q, 2)}
    for tr in trans:
        near = min(even.items(), key=lambda kv: abs(kv[1] - tr['s']))
        tr['nearest_even_threshold'] = {'k': near[0], 's_k': near[1], 'distance': abs(near[1] - tr['s'])}
        print('E. C%d n=1: optimal run type %s -> %s at s = %.12f; nearest even-path threshold P%d: %.12f (|diff| %.1e)' %
              (q, tr['from'], tr['to'], tr['s'], near[0], near[1], abs(near[1] - tr['s'])))
    resE['C%d' % q] = {'u1': u1q, 'start_type': types[0], 'transitions': trans}
res['E_C9_C11'] = resE

# ------------------------------------------------------------------ F. n = 2 branch S20
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
X2 = states(2)
resF = []
for sv in (0.5575, 0.565, 0.58, 0.6, 0.61, 0.6175, 0.625, 0.64, 0.6575):
    W = Wnum(sv, 2)
    out = kkt_active(W, S20)
    p, m, S = out
    Wss = W[np.ix_(S, S)]
    evW = np.linalg.eigvalsh(Wss)
    evK = KT_eigs(p, W)
    iW, iK = inertia(evW, 1e-10), inertia(evK, 1e-10)
    rl = max(L for (_, _, _, L) in runs({X2[i] for i in S}, 2))
    resF.append({'s': sv, 'support': len(S), 'same_as_S20': list(S) == S20, 'm': m, 'W_SS_min_eig': float(evW.min()),
                 'inertia_W_SS': iW, 'inertia_KT_plus_1': (iK[0] + 1, iK[1], iK[2]), 'rank_W_SS': iW[0] + iW[1],
                 'n_plus_W': 29, 'max_run': rl, 'L_allowed': L_allowed(sv)})
    print('F. n=2 s=%.4f |S|=%d (S20: %s) m=%.10f lam_min(W_SS)=%.3e inertia W_SS %s = (1,0,0)+inertia K_T %s; max run %d <= L=%d' %
          (sv, len(S), list(S) == S20, m, evW.min(), iW, (iK[0] + 1, iK[1], iK[2]), rl, L_allowed(sv)))
    assert iW == (iK[0] + 1, iK[1], iK[2]) and rl <= L_allowed(sv)
res['F_n2_S20'] = resF

# ------------------------------------------------------------------ G. p* (n = 3) exact positive definiteness at 3/5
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
assert sum(N87) == 623985576
t35 = Fr(3, 5)


def w3f(i, j, t):
    a = 0
    for u, v in zip(X3[i], X3[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return Fr(0)
    return t ** a


Mx = [[w3f(i, j, t35) for j in S87] for i in S87]
nS = len(S87)
pivots = []
A_ = [row[:] for row in Mx]
for k in range(nS):                       # symmetric Gaussian elimination (LDL^T without pivoting)
    piv = A_[k][k]
    pivots.append(piv)
    if piv == 0:
        break
    for i in range(k + 1, nS):
        if A_[i][k] == 0:
            continue
        f_ = A_[i][k] / piv
        for j in range(k + 1, nS):
            if A_[k][j] != 0:
                A_[i][j] -= f_ * A_[k][j]
all_pos = len(pivots) == nS and all(v > 0 for v in pivots)
# exact KKT check of p* (on-support equality, off-support slack) with the same exact weights
pstar = {i: Fr(nv, 623985576) for i, nv in zip(S87, N87)}
mstar = sum(pstar[i] * pstar[j] * w3f(i, j, t35) for i in S87 for j in S87)
on = max(abs(sum(pstar[j] * w3f(i, j, t35) for j in S87) - mstar) for i in S87)
off = min(sum(pstar[j] * w3f(i, j, t35) for j in S87) - mstar for i in range(343) if i not in pstar)
res['G_pstar_exact'] = {'W_SS_LDL_all_pivots_positive': all_pos, 'min_pivot': float(min(pivots)), 'm': str(mstar),
                        'on_support_residual': float(on), 'min_off_slack': float(off)}
print('G. p* at s=3/5: exact LDL^T of W_SS (87x87 over Q): all pivots positive = %s (min pivot %.4e); m = %s; '
      'on-support residual %s; min off-support slack %.4e > 0' % (all_pos, float(min(pivots)), mstar, on, float(off)))
assert all_pos and on == 0 and off > 0 and mstar == Fr(2218112, 77998197)
W3 = Wnum(0.6, 3)
pf = np.zeros(343)
pf[S87] = np.array(N87) / 623985576
evK = KT_eigs(pf, W3)
evW = np.linalg.eigvalsh(W3[np.ix_(S87, S87)])
print('   numerically: lam_min(K_T) = %.6e, lam_min(W_SS) = %.6e; inertia W_SS %s, K_T %s' %
      (evK.min(), evW.min(), inertia(evW, 1e-10), inertia(evK, 1e-10)))
r87 = runs({X3[i] for i in S87}, 3)
hist = {}
for r in r87:
    hist[r[3]] = hist.get(r[3], 0) + 1
res['G_pstar_exact']['run_length_histogram'] = hist
print('   run-length histogram of supp(p*):', dict(sorted(hist.items())), ' (L(3/5) = %d; 4-runs are the golden fibers)' % L_allowed(0.6))
assert max(hist) <= L_allowed(0.6)
# near 1/phi: W_SS loses exactly 6 eigenvalues (golden runs); K_T loses more because 24 weights -> 0 (six 2x2 squares)
near = []
P_ = {}
for d in (1e-3, 1e-4, 1e-5):
    sv = PHI_INV - d
    W = Wnum(sv, 3)
    evW_ = np.linalg.eigvalsh(W[np.ix_(S87, S87)])
    zz = np.linalg.solve(W[np.ix_(S87, S87)], np.ones(87))
    pp = np.zeros(343)
    pp[S87] = zz / zz.sum()
    P_[d] = pp
    ev = KT_eigs(pp, W)
    nW = int((evW_ < 50 * d).sum())
    near.append({'delta': d, 'W_SS_eigs_O(delta)': nW, 'W_SS_smallest_over_delta': (evW_[:7] / d).tolist(),
                 'KT_smallest_over_delta': (ev[:8] / d).tolist(), 'min_weight': float(pp[S87].min())})
    print('   s = 1/phi - %.0e: W_SS eigenvalues of order delta: %d (ratios %s); K_T smallest/delta %s; min weight %.2e' %
          (d, nW, np.round(evW_[:7] / d, 3), np.round(ev[:8] / d, 4), pp[S87].min()))
ratio = P_[1e-5][S87] / P_[1e-4][S87]
vanish = sorted(X3[S87[i]] for i in range(87) if ratio[i] < 0.2)
squares = []
rest = set(vanish)
for a in sorted(rest):
    for ax1, ax2 in itertools.combinations(range(3), 2):
        for e1 in (1,):
            sq = set()
            for d1, d2 in itertools.product((0, 1), repeat=2):
                b = list(a)
                b[ax1] = (b[ax1] + d1) % 7
                b[ax2] = (b[ax2] + d2) % 7
                sq.add(tuple(b))
            if sq <= rest:
                squares.append(sorted(sq))
                rest -= sq
res['G_pstar_near_golden'] = {'rows': near, 'vanishing_weights': [list(v) for v in vanish], 'num_vanishing': len(vanish),
                              'vanishing_set_is_six_2x2_squares': len(squares) == 6 and not rest,
                              'squares': [[list(v) for v in q_] for q_ in squares]}
print('   weights vanishing linearly at 1/phi: %d states = %d disjoint 2x2 squares (leftover %d); none on the golden runs' %
      (len(vanish), len(squares), len(rest)))
assert all(r['W_SS_eigs_O(delta)'] == 6 for r in near) and len(vanish) == 24 and len(squares) == 6 and not rest


# ------------------------------------------------------------------ helpers: simplex projection, FISTA, C1
def proj_simplex(v):
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    k = np.nonzero(u * np.arange(1, len(v) + 1) > (css - 1))[0][-1]
    return np.maximum(v - (css[k] - 1) / (k + 1), 0)


def fista(W, p0, iters):
    L = 2 * np.linalg.eigvalsh(W)[-1]
    x, y, t = p0.copy(), p0.copy(), 1.0
    for _ in range(iters):
        xn = proj_simplex(y - 2 * (W @ y) / L)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        y = xn + (t - 1) / tn * (xn - x)
        x, t = xn, tn
    return x


def track_kkt(W, S, p_prev):
    out = kkt_active(W, S)
    if out is None:                       # active-set cycling: warm FISTA then refine
        x = fista(W, p_prev, 4000)
        out = kkt_active(W, np.flatnonzero(x > 1e-10))
    return out


ADJ3 = None


def c1_num(p, W, n):
    global ADJ3
    if ADJ3 is None or len(ADJ3) != len(W):
        A1 = np.zeros((7, 7))
        for i in range(7):
            A1[i, (i + 1) % 7] = A1[i, (i - 1) % 7] = 1
        On = np.ones((7, 7))
        ADJ3 = sum(np.kron(np.kron(A1 if k == 0 else On, A1 if k == 1 else On), A1 if k == 2 else On) for k in range(3)) if n == 3 else None
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ3[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    Vr = (Q * (As - h[:, None] - h[None, :] + E) ** 2).sum()
    return 2 * Vh + E - Vr


# ------------------------------------------------------------------ H. p*'s branch below 1/sqrt3 and back up
def run_stats(S, n=3):
    rr = runs({X3[i] for i in S}, n)
    return max(r[3] for r in rr), sum(1 for r in rr if r[3] >= 5)


track, S, p = [], tuple(S87), pf.copy()
for sv in np.arange(0.6, 0.5559, -0.0005):
    W = Wnum(sv, 3)
    p, m, S = track_kkt(W, S, p)
    mr, n5 = run_stats(S)
    track.append({'s': round(float(sv), 4), 'support': len(S), 'm': m, 'max_run': mr, 'num_5runs': n5, 'KT_min': float(KT_eigs(p, W).min())})
down_with_5 = [t_ for t_ in track if t_['num_5runs'] > 0]
print('H. down from 3/5: supports %d -> %d; first s with a 5-run: %s (1/sqrt3 = %.6f); any 5-run above 1/sqrt3: %s; all K_T > 0: %s' %
      (track[0]['support'], track[-1]['support'], down_with_5[0]['s'] if down_with_5 else None, SQ3I,
       any(t_['s'] > SQ3I for t_ in down_with_5), all(t_['KT_min'] > 0 for t_ in track)))
assert not any(t_['s'] > SQ3I for t_ in down_with_5)
up, S_up, p_up = [], S, p
for sv in np.arange(track[-1]['s'], 0.6001, 0.0001):
    W = Wnum(sv, 3)
    p_up, m, S_up = track_kkt(W, S_up, p_up)
    mr, n5 = run_stats(S_up)
    up.append({'s': round(float(sv), 5), 'support': len(S_up), 'max_run': mr, 'num_5runs': n5, 'KT_min': float(KT_eigs(p_up, W).min())})
last5 = [t_ for t_ in up if t_['num_5runs'] > 0]
res['H_branch'] = {'down': track, 'up_summary': {'last_s_with_5run_going_up': last5[-1]['s'] if last5 else None,
                                                 'one_over_sqrt3': SQ3I,
                                                 'KT_min_at_that_s': last5[-1]['KT_min'] if last5 else None},
                   'up': up[::10]}
if last5:
    nxt = up[up.index(last5[-1]) + 1]
    print('   going back up: last s with a 5-run = %.5f (< 1/sqrt3 = %.6f by %.2e); lam_min(K_T) there = %.3e; next step support %d -> %d' %
          (last5[-1]['s'], SQ3I, SQ3I - last5[-1]['s'], last5[-1]['KT_min'], last5[-1]['support'], nxt['support']))
    assert last5[-1]['s'] < SQ3I
else:
    print('   no 5-run appeared on this branch')

# ------------------------------------------------------------------ I. above 1/phi: the 63-state continuation is a saddle
W = Wnum(PHI_INV - 1e-7, 3)
zz = np.linalg.solve(W[np.ix_(S87, S87)], np.ones(87))
p0 = np.zeros(343)
p0[S87] = zz / zz.sum()
S63 = [i for i in S87 if p0[i] > 1e-5]
rng = np.random.default_rng(1)
resI = []
for sv in (34 / 55, 0.625):
    W = Wnum(sv, 3)
    zz = np.linalg.solve(W[np.ix_(S63, S63)], np.ones(63))
    q = np.zeros(343)
    q[S63] = zz / zz.sum()
    msad = 1 / zz.sum()
    sl = W @ q - msad
    sl[S63] = np.inf
    eK = KT_eigs(q, W)
    eW = np.linalg.eigvalsh(W[np.ix_(S63, S63)])
    Ws = W[np.ix_(S63, S63)]
    B = np.eye(63) - np.ones((63, 63)) / 63
    ev, V = np.linalg.eigh(B @ Ws @ B)
    neg = V[:, ev < -1e-10]
    found = {}
    for trial in range(40):
        d = np.zeros(343)
        d[S63] = neg @ rng.standard_normal(neg.shape[1])
        d[S63] -= d[S63].mean()
        start = np.maximum(q + 0.3 * q[S63].min() / np.abs(d[S63]).max() * d, 0)
        x = fista(W, start / start.sum(), 6000)
        out = kkt_active(W, np.flatnonzero(x > 1e-9))
        if out is None:
            continue
        pp, m, S = out
        key = (len(S), round(m, 12))
        if key in found:
            continue
        evK = KT_eigs(pp, W)
        slk = W @ pp - m
        slk[list(S)] = np.inf
        found[key] = {'m': m, 'support': len(S), 'KT_min': float(evK.min()), 'min_slack': float(slk.min()),
                      'max_run': max(r[3] for r in runs({X3[i] for i in S}, 3)), 'C1': float(c1_num(pp, W, 3)), 'S': list(S)}
    best = sorted(found.values(), key=lambda r: r['m'])
    row = {'s': sv, 'saddle_m': msad, 'saddle_support': 63, 'saddle_min_weight': float(q[S63].min()), 'saddle_min_slack': float(sl.min()),
           'saddle_n_minus_KT': int((eK < -1e-12).sum()), 'saddle_n_minus_W_SS': int((eW < -1e-12).sum()),
           'saddle_C1': float(c1_num(q, W, 3)), 'descended_minima': [{k: v for k, v in r.items() if k != 'S'} for r in best[:6]]}
    resI.append(row)
    print('I. s=%.6f: 63-state KKT continuation of p*: index n_-(K_T)=%d = n_-(W_SS)=%d (a saddle), m=%.12f, C1=%.6f' %
          (sv, row['saddle_n_minus_KT'], row['saddle_n_minus_W_SS'], msad, row['saddle_C1']))
    for r in best[:4]:
        print('     descended strict local min: |S|=%d m=%.12f (saddle - m = %.2e) lam_min(K_T)=%.3e slack=%.2e max run %d C1=%.6f' %
              (r['support'], r['m'], msad - r['m'], r['KT_min'], r['min_slack'], r['max_run'], r['C1']))
    assert row['saddle_n_minus_KT'] == 6 == row['saddle_n_minus_W_SS']
    assert all(r['max_run'] <= L_allowed(sv) and r['KT_min'] > 0 for r in best)
    if abs(sv - 34 / 55) < 1e-15:
        S_best = best[0]['S']
res['I_above_golden'] = resI

# exact check of the lowest descended point at s = 34/55: exact KKT, exact positive definite W_SS, exact C1
t = Fr(34, 55)
zS = DomainMatrix([[sp.QQ(*(lambda f: (f.numerator, f.denominator))(w3f(i, j, t))) for j in S_best] for i in S_best],
                  (len(S_best), len(S_best)), sp.QQ).lu_solve(DomainMatrix([[sp.QQ(1)] for _ in S_best], (len(S_best), 1), sp.QQ)).to_list()
zS = [Fr(int(r[0].numerator), int(r[0].denominator)) for r in zS]
totS = sum(zS)
pe = {i: v / totS for i, v in zip(S_best, zS)}
me = 1 / totS
Wp = {x_: sum(pe[y_] * w3f(x_, y_, t) for y_ in S_best) for x_ in range(343)}
exact_kkt = all(v > 0 for v in pe.values()) and all(Wp[x_] == me for x_ in S_best) and min(Wp[x_] - me for x_ in range(343) if x_ not in pe) > 0
Mx = [[w3f(i, j, t) for j in S_best] for i in S_best]
A_ = [row[:] for row in Mx]
pivs = []
for k in range(len(S_best)):
    pv = A_[k][k]
    pivs.append(pv)
    if pv <= 0:
        break
    for i in range(k + 1, len(S_best)):
        if A_[i][k]:
            f_ = A_[i][k] / pv
            for j in range(k + 1, len(S_best)):
                if A_[k][j]:
                    A_[i][j] -= f_ * A_[k][j]
pd_exact = len(pivs) == len(S_best) and all(v > 0 for v in pivs)


def adjc(x_, y_):
    return sum(1 for u, v in zip(X3[x_], X3[y_]) if (u - v) % 7 in (1, 6))


h = {x_: sum(pe[y_] * w3f(x_, y_, t) * adjc(x_, y_) for y_ in S_best) / me for x_ in S_best}
E = sum(pe[x_] * h[x_] for x_ in S_best)
Vh = sum(pe[x_] * (h[x_] - E) ** 2 for x_ in S_best)
Vr = sum(pe[x_] * pe[y_] * w3f(x_, y_, t) / me * (adjc(x_, y_) - h[x_] - h[y_] + E) ** 2 for x_ in S_best for y_ in S_best)
C1e = 2 * Vh + E - Vr
res['I_exact_at_34_55'] = {'support': len(S_best), 'm': str(me), 'exact_KKT_with_positive_slack': exact_kkt,
                           'W_SS_positive_definite_exact': pd_exact, 'C1': float(C1e), 'C1_positive_exact': C1e > 0,
                           'm1': '89/288', 'm1_times_m_saddle_note': 'see I_above_golden'}
print('   exact at 34/55: descended point |S|=%d, exact KKT with positive slacks: %s, W_SS positive definite (exact LDL): %s, '
      'm = %.15f, C1 = %.9f (exact, > 0: %s)' % (len(S_best), exact_kkt, pd_exact, float(me), float(C1e), C1e > 0))
assert exact_kkt and pd_exact

# ------------------------------------------------------------------ J. n = 2: S20 ends exactly at 1/phi (square weights)
sS = sp.symbols('s')
Ff = sp.QQ.frac_field(sS)


def w2s(i, j):
    a = 0
    for u, v in zip(X2[i], X2[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return 0
    return sS ** a


Mf = DomainMatrix([[Ff.from_sympy(w2s(i, j)) for j in S20] for i in S20], (20, 20), Ff)
zf = [Ff.to_sympy(r[0]) for r in Mf.lu_solve(DomainMatrix([[Ff.one] for _ in S20], (20, 1), Ff)).to_list()]
golden_zero = []
for k, i in enumerate(S20):
    num_, den_ = sp.fraction(sp.factor(zf[k]))
    if sp.Poly(num_, sS).rem(sp.Poly(sS ** 2 + sS - 1, sS)).is_zero:
        golden_zero.append((X2[i], str(sp.factor(zf[k]))))
res['J_S20_golden_square'] = {'states_with_weight_factor_s2+s-1': [[list(g[0]), g[1]] for g in golden_zero]}
print('J. n=2 S20: unnormalised KKT weights with numerator factor s^2+s-1 (vanish exactly at 1/phi):')
for g in golden_zero:
    print('     %s : %s' % g)
assert sorted(g[0] for g in golden_zero) == [(2, 2), (2, 3), (3, 2), (3, 3)]
# mechanism: S20 = pinwheel P (square Q + four arms) disjoint-union R with no adjacency between P and R; the arms are
# mutually non-adjacent, and each square state sees one arm at a = 1 (weight s) and one at a = 2 (weight s^2)
Q4 = [(2, 2), (2, 3), (3, 2), (3, 3)]
arms = [(1, 2), (2, 4), (3, 1), (4, 3)]
Pset = Q4 + arms
Rset = [X2[i] for i in S20 if X2[i] not in Pset]
adjw = lambda a_, b_: w2s(X2.index(a_), X2.index(b_))
no_PR = all(adjw(a_, b_) == 0 for a_ in Pset for b_ in Rset)
arms_indep = all(adjw(a_, b_) == 0 for a_ in arms for b_ in arms if a_ != b_)
coup = {y_: sp.expand(sum(adjw(y_, a_) for a_ in arms)) for y_ in Q4}
res['J_S20_golden_square']['mechanism'] = {'P_R_disconnected': no_PR, 'arms_independent': arms_indep,
                                           'square_coupling_to_arms': {str(k_): str(v_) for k_, v_ in coup.items()}}
print('   mechanism: S20 = pinwheel (square + arms) + 12 other states with no adjacency between them: %s; arms independent: %s;'
      ' each square state couples to the arms by %s, so its slack against the 4 arms is s + s^2 - 1 = 0 exactly at 1/phi' %
      (no_PR, arms_indep, set(map(str, coup.values()))))
assert no_PR and arms_indep and all(v_ == sS + sS ** 2 for v_ in coup.values())
OUT.write_text(json.dumps(res, indent=1, default=lambda o: o.item() if isinstance(o, (np.integer, np.floating, np.bool_)) else str(o)) + '\n')
print('wrote', OUT.name)
