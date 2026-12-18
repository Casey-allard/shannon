#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-19 (S20 pinwheel and its end at 1/phi), G-28 (pins of 2-D shapes),
and a probe of the scope of G-10's last sentence ("1/sqrt3 and 1/sqrt2 cannot be pins") for 2-D shapes at n = 2.

Methods: exact rational / Q(sqrt5) / Q(r) arithmetic (hand-written classes), polynomial identities proved by
evaluation at more points than the degree, an own multistart + active-set search for the n = 2 optimum
(different from the sibling seats' tracking), a polyplet (king-connected) census up to 6 cells.
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import (INVPHI, QS5, NumberField, inertia, kkt_exact, nullspace, rank,  # noqa: E402
                              slacks_exact, solve, states, W_sub, Wentry, runs_along, _iszero)

mp.mp.dps = 60
OUT = {}
rng = np.random.default_rng(2718)
ST2 = states(2)


def det_frac(M):
    A = [list(r) for r in M]
    n = len(A)
    d = Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = Fr(A[r][c]) / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return d


# --------------------------------------------------------------------------------------------------- G-19
S20i = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S20 = [divmod(i, 7) for i in S20i]
square = [(2, 2), (2, 3), (3, 2), (3, 3)]
arms = [(1, 2), (2, 4), (3, 1), (4, 3)]
pin = square + arms
rest = [x for x in S20 if x not in pin]
ssym = sp.Symbol('s')
g19 = {'decoded': S20, 'square_in_S20': all(x in S20 for x in square), 'arms_in_S20': all(x in S20 for x in arms), 'rest_size': len(rest)}
g19['pinwheel_rest_no_adjacency'] = all(Wentry(a, b, ssym) == 0 for a in pin for b in rest)
g19['arms_mutually_nonadjacent'] = all(Wentry(a, b, ssym) == 0 for a in arms for b in arms if a != b)
g19['square_to_arms_coupling'] = {str(x): str(sp.expand(sum(Wentry(x, a, ssym) for a in arms))) for x in square}
g19['max_axis_run'] = max(r[2] for r in runs_along(S20, 2))
# exact weights: compare with (s^2+s-1)/((s-1)(s+1)^3) at 40 rational points (identity of degree <= 20)
pts = [Fr(j, 97) for j in range(30, 96) if j % 2 == 0][:40]
ok_w = True
for s in pts:
    z, p, m = kkt_exact(S20, s)
    pred = (s * s + s - 1) / ((s - 1) * (s + 1) ** 3)
    ok_w &= all(z[S20.index(x)] == pred for x in square)
g19['square_weight_formula_identity_40pts'] = ok_w
# validity of S20 up to 1/phi and beyond
val = []
for s in (Fr(57, 100), Fr(3, 5), Fr(61, 100), Fr(615, 1000), Fr(6175, 10000), Fr(618, 1000), Fr(61803, 100000), Fr(6181, 10000), Fr(62, 100)):
    z, p, m = kkt_exact(S20, s)
    sl = slacks_exact(S20, p, m, s, 2)
    iner = inertia(W_sub(S20, s))
    val.append({'s': str(s), 'min_weight': float(min(p)), 'min_slack': float(min(sl.values())), 'W_SS_inertia': list(iner),
                'valid_strict_local_min': min(p) > 0 and min(sl.values()) > 0 and iner == (20, 0, 0)})
g19['validity'] = val
# at 1/phi (exact Q(sqrt5)): square weights zero, W_S20 positive definite, S16 KKT coincides, square slacks zero
zq, pq, mq = kkt_exact(S20, INVPHI)
S16 = [x for x in S20 if x not in square]
z16, p16, m16 = kkt_exact(S16, INVPHI)
sl16 = slacks_exact(S16, p16, m16, INVPHI, 2)
g19['at_inv_phi'] = {'square_weights_zero': all(pq[S20.index(x)].iszero() for x in square),
                     'other_weights_positive': all(pq[i].sign() > 0 for i, x in enumerate(S20) if x not in square),
                     'W_S20_inertia': list(inertia(W_sub(S20, INVPHI))), 'm_S20_eq_m_S16': (mq - m16).iszero(),
                     'square_slacks_vs_S16_zero': all(sl16[x].iszero() for x in square),
                     'other_slacks_vs_S16_positive': all(v.sign() > 0 for y, v in sl16.items() if y not in square)}
# just above 1/phi: S20 invalid (square weights negative), S16 valid
above = []
for s in (Fr(6181, 10000), Fr(5, 8), Fr(16, 25)):
    z, p, m = kkt_exact(S20, s)
    z2, p2, m2 = kkt_exact(S16, s)
    sl2 = slacks_exact(S16, p2, m2, s, 2)
    above.append({'s': str(s), 'S20_square_weight_sign': float(p[S20.index((2, 2))]), 'S16_min_weight': float(min(p2)), 'S16_min_slack': float(min(sl2.values())),
                  'S16_inertia': list(inertia(W_sub(S16, s)))})
g19['above'] = above
g19['all_ok'] = (g19['square_in_S20'] and g19['arms_in_S20'] and g19['rest_size'] == 12 and g19['pinwheel_rest_no_adjacency']
                 and g19['arms_mutually_nonadjacent'] and set(g19['square_to_arms_coupling'].values()) == {'s**2 + s'} and ok_w
                 and all(v['valid_strict_local_min'] for v in val if Fr(v['s']) < Fr(618034, 1000000))
                 and not any(v['valid_strict_local_min'] for v in val if Fr(v['s']) > Fr(618034, 1000000))
                 and all(g19['at_inv_phi'][k] for k in ('square_weights_zero', 'other_weights_positive', 'm_S20_eq_m_S16', 'square_slacks_vs_S16_zero', 'other_slacks_vs_S16_positive'))
                 and g19['at_inv_phi']['W_S20_inertia'] == [20, 0, 0] and g19['max_axis_run'] == 3
                 and all(a['S20_square_weight_sign'] < 0 and a['S16_min_weight'] > 0 and a['S16_min_slack'] > 0 and a['S16_inertia'] == [16, 0, 0] for a in above))
OUT['G-19'] = g19
print('G-19', {k: v for k, v in g19.items() if k not in ('validity', 'above', 'decoded')})
for v in val:
    print('    ', v)
for a in above:
    print('    ', a)


# --------------------------------------------------------------------------------------- n = 2 global search
W2f = lambda s: np.kron(np.eye(7) + s * A7, np.eye(7) + s * A7)  # noqa: E731
A7 = np.array([[1.0 if (i - j) % 7 in (1, 6) else 0.0 for j in range(7)] for i in range(7)])


def polish(W, p):
    S = set(np.flatnonzero(p > 1e-9).tolist())
    for _ in range(500):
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


def global_n2(s, starts=600, iters=4000):
    W = W2f(s)
    P = np.vstack([rng.dirichlet(np.full(49, a)) for a in rng.choice([0.05, 0.2, 1.0], size=starts)])
    for _ in range(iters):                         # multiplicative (replicator-type) descent, all starts at once
        G = P @ W
        f = np.einsum('ij,ij->i', P, G)
        P = P * np.exp(-8.0 * (G - f[:, None]))
        P /= P.sum(axis=1, keepdims=True)
    best = None
    for p in P:
        r = polish(W, p)
        if r and (best is None or r[0] < best[0] - 1e-15):
            best = r
    return best


# --------------------------------------------------------------------------------------------------- G-28
F = [(0, 0), (1, 1), (1, 2), (1, 3), (2, 1)]
Fp = [(0, 0), (0, 1), (0, 2), (1, 3), (1, 4)]
g28 = {}
poly_r = sp.Poly(ssym ** 4 - ssym ** 3 + ssym ** 2 + ssym - 1, ssym)
poly_r2 = sp.Poly(ssym ** 4 + ssym ** 3 + ssym ** 2 - ssym - 1, ssym)
poly_q = sp.Poly(ssym ** 4 + 2 * ssym ** 2 - 1, ssym)
g28['irreducible'] = {'s^4-s^3+s^2+s-1': poly_r.is_irreducible, 's^4+2s^2-1': poly_q.is_irreducible}
detF_ok = all(det_frac(W_sub(F, s)) == (s ** 4 - s ** 3 + s ** 2 + s - 1) * (s ** 4 + s ** 3 + s ** 2 - s - 1) for s in [Fr(j, 17) for j in range(-12, 13)])
detFp_ok = all(det_frac(W_sub(Fp, s)) == (s - 1) * (s + 1) * (s ** 4 + 2 * s ** 2 - 1) for s in [Fr(j, 17) for j in range(-12, 13)])
roots_r = sorted(float(x) for x in sp.Poly(poly_r * poly_r2).real_roots() if x > 0)
roots_q = sorted(float(x) for x in sp.Poly((ssym - 1) * (ssym + 1) * poly_q.as_expr(), ssym).real_roots() if x > 0)
r_val = mp.findroot(lambda x: x ** 4 - x ** 3 + x ** 2 + x - 1, 0.66)
q_val = mp.sqrt(mp.sqrt(2) - 1)
Kr = NumberField([-1, 1, 1, -1, 1], r_val)
Kq = NumberField([-1, 0, 2, 0, 1], q_val)
res = {}
for name, shape, K in (('F_0.660993', F, Kr), ("F'_0.643594", Fp, Kq)):
    s = K.gen()
    M = W_sub(shape, s)
    ns = nullspace(M)
    sums = [sum(v[1:], v[0]) for v in ns]
    lam_below = float(min(np.linalg.eigvalsh(np.array([[float(Wentry(a, b, float(K.root) - 1e-6)) for b in shape] for a in shape]))))
    lam_above = float(min(np.linalg.eigvalsh(np.array([[float(Wentry(a, b, float(K.root) + 1e-6)) for b in shape] for a in shape]))))
    res[name] = {'threshold': float(K.root), 'rank': rank(M), 'kernel_dim': len(ns), 'null_sum_exactly_zero': [x.iszero() for x in sums],
                 'null_vector': [float(x) for x in ns[0]], 'lam_min_below': lam_below, 'lam_min_above': lam_above}
g28['shapes'] = res
g28['det_identities'] = {'F': detF_ok, "F'": detFp_ok}
g28['positive_roots'] = {'F': roots_r, "F'": roots_q}
print('G-28 shapes:', res, g28['det_identities'], g28['positive_roots'], g28['irreducible'])

# the n = 2 optimum between 1/phi and r, and at r
branch = {}
for sv in (0.625, 0.64, 0.6435, 0.6437, 0.65, 0.66, 0.6609, 0.6611, 0.662, 0.665):
    m, idx = global_n2(sv)
    branch[sv] = (m, [ST2[i] for i in idx])
    print('   n=2 global (multistart) at s=%.4f: m=%.12f |S|=%d' % (sv, m, len(idx)))
S16b = branch[0.65][1]
same_support_0_625_to_0_66 = all(branch[sv][1] == S16b for sv in (0.625, 0.64, 0.6435, 0.6437, 0.65, 0.66, 0.6609))
g28['branch_supports'] = {str(k): [len(v[1]), v[0]] for k, v in branch.items()}
g28['support_constant_on_[0.625,0.6609]'] = same_support_0_625_to_0_66
g28['support_after_r'] = [len(branch[0.6611][1]), len(branch[0.665][1])]
# exact: is S16 a valid strict local min just below r, and what happens at r (in Q(r))?
s_below = Fr(66099, 100000)
z, p, m = kkt_exact(S16b, s_below)
sl = slacks_exact(S16b, p, m, s_below, 2)
g28['S16_at_0.66099'] = {'min_weight': float(min(p)), 'min_slack': float(min(sl.values())), 'inertia': list(inertia(W_sub(S16b, s_below)))}
sr = Kr.gen()
Mr = W_sub(S16b, sr)
nsr = nullspace(Mr)
g28['S16_at_r'] = {'rank': rank(Mr), 'kernel_dim': len(nsr), 'null_sums_zero': [_iszero(sum(v[1:], v[0])) for v in nsr],
                   'null_supports': [[S16b[i] for i, x in enumerate(v) if not _iszero(x)] for v in nsr]}


# symmetry: affine maps of Z7^2 preserving C7 x C7 adjacency (translations, reflections per axis, swap)
def images(shape):
    out = set()
    for sw in (False, True):
        for e1 in (1, -1):
            for e2 in (1, -1):
                for t1 in range(7):
                    for t2 in range(7):
                        img = []
                        for (a, b) in shape:
                            if sw:
                                a, b = b, a
                            img.append(((e1 * a + t1) % 7, (e2 * b + t2) % 7))
                        out.add(frozenset(img))
    return out


Fimgs, Fpimgs = images(F), images(Fp)
S16set = set(S16b)
g28['copies_of_F_in_S16'] = [sorted(c) for c in Fimgs if c <= S16set]
g28["copies_of_F'_in_S16"] = [sorted(c) for c in Fpimgs if c <= S16set]
S20set = set(S20)
g28["copies_of_F'_in_S20"] = len([c for c in Fpimgs if c <= S20set])
# does each null vector of W_S16(r) live on a copy of F?
g28['null_supports_are_copies_of_F'] = [frozenset(sup) in Fimgs for sup in g28['S16_at_r']['null_supports']]
g28['all_ok'] = (detF_ok and detFp_ok and res['F_0.660993']['kernel_dim'] == 1 and all(res['F_0.660993']['null_sum_exactly_zero'])
                 and res["F'_0.643594"]['kernel_dim'] == 1 and not any(res["F'_0.643594"]['null_sum_exactly_zero'])
                 and abs(roots_r[0] - 0.660992531890) < 1e-11 and g28['irreducible']['s^4-s^3+s^2+s-1'])
OUT['G-28'] = g28
print('G-28', {k: v for k, v in g28.items() if k not in ('shapes',)})


# ------------------------------------------------------------------------- G-10 scope probe: 2-D shapes at n = 2
def polyplets(maxn):
    nb = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0)]
    level = {frozenset([(0, 0)])}
    allp = {1: level}
    for size in range(2, maxn + 1):
        new = set()
        for P in level:
            for (x, y) in P:
                for dx, dy in nb:
                    c = (x + dx, y + dy)
                    if c in P:
                        continue
                    Q = P | {c}
                    mx = min(a for a, b in Q)
                    my = min(b for a, b in Q)
                    new.add(frozenset((a - mx, b - my) for a, b in Q))
        allp[size] = new
        level = new
    return allp


pp = polyplets(6)
g10p = {'counts': {k: len(v) for k, v in pp.items()}}
targets = {'1/sqrt2': 1 / np.sqrt(2), '1/sqrt3': 1 / np.sqrt(3)}
hits = {k: [] for k in targets}


def lam_min(shape, s):
    M = np.array([[float(Wentry(a, b, s)) for b in shape] for a in shape])
    return np.linalg.eigvalsh(M)[0]


for size in range(2, 7):
    for P in pp[size]:
        shape = sorted(((a % 7, b % 7) for a, b in P))
        if len(set(shape)) < len(shape) or max(a for a, b in P) > 6 or max(b for a, b in P) > 6:
            continue
        if lam_min(shape, 1.0) > 1e-12:
            continue
        lo, hi = 0.55, 1.0
        if lam_min(shape, lo) <= 0:
            continue
        for _ in range(60):
            mid = (lo + hi) / 2
            if lam_min(shape, mid) > 0:
                lo = mid
            else:
                hi = mid
        for name, tv in targets.items():
            if abs(lo - tv) < 1e-10:
                M = np.array([[float(Wentry(a, b, tv)) for b in shape] for a in shape])
                w, V = np.linalg.eigh(M)
                ker = V[:, np.abs(w) < 1e-9]
                proj1 = float(np.linalg.norm(ker.T @ np.ones(len(shape))))
                runs = runs_along(shape, 2)
                need = 3 if name == '1/sqrt2' else 5
                hits[name].append({'shape': shape, 'kernel_dim': ker.shape[1], '|proj of 1 on kernel|': proj1,
                                   'contains_axis_run_of_length': max(r[2] for r in runs), 'has_forbidden_axis_run': max(r[2] for r in runs) >= need})
g10p['shapes_with_threshold_at'] = {k: len(v) for k, v in hits.items()}
g10p['zero_sum_kernel_at_threshold'] = {k: [h for h in v if h['|proj of 1 on kernel|'] < 1e-9] for k, v in hits.items()}
g10p['zero_sum_kernel_without_axis_run'] = {k: [h for h in v if h['|proj of 1 on kernel|'] < 1e-9 and not h['has_forbidden_axis_run']] for k, v in hits.items()}
g10p['all_threshold_shapes_contain_the_odd_axis_run'] = {k: all(h['has_forbidden_axis_run'] for h in v) for k, v in hits.items()}
OUT['G-10_scope_probe_n2_shapes'] = g10p
print('G-10 probe: polyplet counts', g10p['counts'], 'shapes with threshold exactly at', g10p['shapes_with_threshold_at'],
      'zero-sum kernels:', {k: len(v) for k, v in g10p['zero_sum_kernel_at_threshold'].items()},
      'zero-sum kernels without the odd axis run:', {k: len(v) for k, v in g10p['zero_sum_kernel_without_axis_run'].items()},
      'all contain the odd axis run:', g10p['all_threshold_shapes_contain_the_odd_axis_run'])

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_n2.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print('wrote geometry_adv_n2.json')
