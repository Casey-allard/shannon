#!/usr/bin/env python3
"""Adversarial findings for seat GEOMETRY, all in exact arithmetic:

(A) G-22: "products of strict local minima are strict local minima" fails for degenerate strict minima of general
    symmetric W.  W = 1/2 J + diag-block [[11/10, -1],[-1, 11/10]] and V = 1/2 J + [[1/10, 1],[1, 1/10]] (on states 2,3):
    e_1 is a strict (even global) minimiser of p^T W p and of q^T V q (zero slacks), but e_1 (x) e_1 is not even a
    local minimiser of P^T (W (x) V) P.  Plus a numerical search for a counterexample with NONNEGATIVE entries.
(B) G-10 scope: the 'diamond' {(0,1),(1,0),(2,1),(1,2)} in C7 x C7 has Gram I + s^2 A(C4): positive definite below
    1/sqrt2, singular at 1/sqrt2 with the zero-sum null vector (1,-1,1,-1), indefinite above.  By Thm 2.6(iii) it can
    pin at 1/sqrt2, so "1/sqrt2 cannot be a pin" holds only for axis runs.
(C) G-28 attribution: the n = 2 branch S16 = S20 minus the square {2,3}^2 (the continuation past 1/phi) contains no
    copy of the 5-cell shape F; at r (root of s^4 - s^3 + s^2 + s - 1) W_S16 has a 2-dim kernel spanned by zero-sum
    vectors living on two 6-cell zigzag paths with edge weights (s, s^2, s, s^2, s), whose Gram has the same
    determinant (s^4 - s^3 + s^2 + s - 1)(s^4 + s^3 + s^2 - s - 1) as F.
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import NumberField, _iszero, inertia, kkt_exact, nullspace, rank, runs_along, slacks_exact, W_sub, Wentry  # noqa: E402

OUT = {}

# ------------------------------------------------------------------------------------------------------ (A)
h = Fr(1, 2)
W = [[h, h, h], [h, h + Fr(11, 10), h - 1], [h, h - 1, h + Fr(11, 10)]]
V = [[h, h, h], [h, h + Fr(1, 10), h + 1], [h, h + 1, h + Fr(1, 10)]]


def quad(M, p):
    return sum(p[i] * M[i][j] * p[j] for i in range(len(p)) for j in range(len(p)))


# strictness of e1: for p = (1 - t2 - t3, t2, t3), f(p) - 1/2 = t^T A' t with A' = W_ZZ - 1/2 J
Ap = [[W[i][j] - h for j in (1, 2)] for i in (1, 2)]
Bp = [[V[i][j] - h for j in (1, 2)] for i in (1, 2)]
A_PD = inertia(Ap) == (2, 0, 0)                                # positive definite -> strictly copositive
B_pos = all(Bp[i][j] > 0 for i in range(2) for j in range(2))  # entrywise positive -> strictly copositive
slacksW = [sum(W[y][x] * (1 if x == 0 else 0) for x in range(3)) - W[0][0] for y in (1, 2)]
slacksV = [sum(V[y][x] * (1 if x == 0 else 0) for x in range(3)) - V[0][0] for y in (1, 2)]
WV = [[W[a // 3][b // 3] * V[a % 3][b % 3] for b in range(9)] for a in range(9)]
P0 = [Fr(1)] + [Fr(0)] * 8
D = [Fr(0)] * 9
D[0], D[4], D[8] = Fr(-2), Fr(1), Fr(1)                      # states (1,1), (2,2), (3,3) in 1-based labels
lin = sum(P0[a] * WV[a][b] * D[b] for a in range(9) for b in range(9))
qd = quad(WV, D)
ts = [Fr(1, 10 ** k) for k in range(1, 6)]
vals = [quad(WV, [P0[i] + t * D[i] for i in range(9)]) for t in ts]
A = {'W': [[str(x) for x in r] for r in W], 'V': [[str(x) for x in r] for r in V], 'A_prime_PD': A_PD, 'B_prime_entrywise_positive': B_pos,
     'zero_slacks_W': [str(x) for x in slacksW], 'zero_slacks_V': [str(x) for x in slacksV],
     'product_value': str(quad(WV, P0)), 'grad_dot_D': str(lin), 'D^T(WxV)D': str(qd),
     'F(P0 + tD) - F(P0)': {str(t): str(v - quad(WV, P0)) for t, v in zip(ts, vals)}}
A['counterexample_valid'] = A_PD and B_pos and all(x == 0 for x in slacksW + slacksV) and lin == 0 and qd < 0 and all(v < quad(WV, P0) for v in vals)
print('(A) G-22 counterexample:', A)

# numerical search for a counterexample with nonnegative entries (vertex minima e1 with zero slacks on Z, Z')
rng = np.random.default_rng(99)


def strictly_copositive_2(M):
    a, b, c = M[0, 0], M[0, 1], M[1, 1]
    return a > 1e-9 and c > 1e-9 and b > -np.sqrt(a * c) + 1e-9


def strictly_copositive_3(M):
    """Strict copositivity of a symmetric 3x3 matrix (Hadeler / Chang-Sederberg criterion, strict form)."""
    a, b, c = M[0, 0], M[1, 1], M[2, 2]
    if min(a, b, c) <= 1e-9:
        return False
    x, y, z = M[0, 1], M[0, 2], M[1, 2]
    ra, rb, rc = np.sqrt(a), np.sqrt(b), np.sqrt(c)
    if x <= -ra * rb + 1e-9 or y <= -ra * rc + 1e-9 or z <= -rb * rc + 1e-9:
        return False
    return ra * rb * rc + x * rc + y * rb + z * ra + np.sqrt(2 * (x + ra * rb) * (y + ra * rc) * (z + rb * rc)) > 1e-9


best_neg = None
tries = 0
for trial in range(6000):
    k = int(rng.integers(2, 4))
    m1, m2 = rng.uniform(0.05, 1.0, size=2)
    Ap_ = rng.uniform(-1, 3, size=(k, k))
    Ap_ = (Ap_ + Ap_.T) / 2
    Bp_ = rng.uniform(-1, 3, size=(k, k))
    Bp_ = (Bp_ + Bp_.T) / 2
    if (Ap_ + m1).min() < 0 or (Bp_ + m2).min() < 0:          # nonnegative W, V
        continue
    # strict copositivity check of A', B' by sampling the simplex densely (k <= 3) + exact 2x2 test
    if k == 2 and not (strictly_copositive_2(Ap_) and strictly_copositive_2(Bp_)):
        continue
    if k == 3 and not (strictly_copositive_3(Ap_) and strictly_copositive_3(Bp_)):
        continue
    tries += 1
    Wt = np.full((k + 1, k + 1), m1)
    Wt[1:, 1:] += Ap_
    Vt = np.full((k + 1, k + 1), m2)
    Vt[1:, 1:] += Bp_
    M = np.kron(Wt, Vt)
    n = (k + 1) ** 2
    # minimise D^T M D over critical directions D = -sum(t) e_0 + t, t >= 0 on the other n-1 states, |t|_1 = 1:
    # D^T M D = t^T (M_rest - m1 m2 J) t (row 0 of M equals m1 m2 on every state); standard QP on the simplex,
    # solved by vectorised multiplicative descent from 64 starts
    Mt = M[1:, 1:] - m1 * m2
    T = rng.dirichlet(np.full(n - 1, 0.5), size=64)
    for _ in range(3000):
        G = T @ Mt
        f = np.einsum('ij,ij->i', T, G)
        T = T * np.exp(-2.0 * (G - f[:, None]) / max(1.0, np.abs(Mt).max()))
        T /= T.sum(axis=1, keepdims=True)
    v = float(np.einsum('ij,jk,ik->i', T, Mt, T).min())
    if best_neg is None or v < best_neg[0]:
        best_neg = (v, k, m1, m2, Ap_.tolist(), Bp_.tolist())
A['nonnegative_search'] = {'instances_tested': tries, 'min_critical_quadratic_form': best_neg[0] if best_neg else None,
                           'found_nonnegative_counterexample': bool(best_neg and best_neg[0] < -1e-9),
                           'example': best_neg[1:] if best_neg and best_neg[0] < -1e-9 else None}
print('(A) nonnegative-entry search:', A['nonnegative_search'])
OUT['A_G22_counterexample'] = A

# ------------------------------------------------------------------------------------------------------ (B)
diamond = [(0, 1), (1, 0), (2, 1), (1, 2)]
s2 = Fr(1, 2)                         # the Gram only involves s^2 (all four adjacencies are diagonal)
Wd = [[(1 if a == b else (s2 if all((x - y) % 7 in (1, 6) for x, y in zip(a, b)) else (0 if Wentry(a, b, Fr(1, 3)) == 0 else None)))
       for b in diamond] for a in diamond]
assert all(e is not None for r in Wd for e in r)
nsd = nullspace(Wd)
B = {'Gram_at_s^2=1/2': [[str(e) for e in r] for r in Wd], 'kernel_dim': len(nsd), 'null_vector': [str(x) for x in nsd[0]],
     'null_sum_zero': sum(nsd[0]) == 0, 'inertia_below(s^2=12/25)': None, 'inertia_above(s^2=13/25)': None,
     'axis_runs_max': max(r[2] for r in runs_along(diamond, 2))}
for lab, q in (('inertia_below(s^2=12/25)', Fr(12, 25)), ('inertia_above(s^2=13/25)', Fr(13, 25))):
    Mq = [[(1 if a == b else (q if all((x - y) % 7 in (1, 6) for x, y in zip(a, b)) else 0)) for b in diamond] for a in diamond]
    B[lab] = list(inertia(Mq))
B['pin_possible_at_1/sqrt2'] = B['kernel_dim'] == 1 and B['null_sum_zero'] and B['inertia_below(s^2=12/25)'] == [4, 0, 0] and B['inertia_above(s^2=13/25)'][1] == 1
print('(B) diamond:', B)
OUT['B_G10_diamond'] = B

# ------------------------------------------------------------------------------------------------------ (C)
S20i = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S20 = [divmod(i, 7) for i in S20i]
S16 = [x for x in S20 if x not in [(2, 2), (2, 3), (3, 2), (3, 3)]]
F = [(0, 0), (1, 1), (1, 2), (1, 3), (2, 1)]
zig = [(0, 0), (0, 1), (1, 2), (1, 3), (2, 4), (2, 5)]          # path with edge weights s, s^2, s, s^2, s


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


r = mp.findroot(lambda x: x ** 4 - x ** 3 + x ** 2 + x - 1, 0.66)
K = NumberField([-1, 1, 1, -1, 1], r)
sr = K.gen()
M = [[(e if hasattr(e, 'iszero') else K.el([e])) for e in row] for row in W_sub(S16, sr)]
ns = nullspace(M)
sup = [frozenset(S16[i] for i, x in enumerate(v) if not _iszero(x)) for v in ns]
# a basis whose supports are minimal: try combinations to isolate each zigzag
zig_imgs = images(zig)
F_imgs = images(F)
S16set = set(S16)
zig_in_S16 = [sorted(c) for c in zig_imgs if c <= S16set]
F_in_S16 = [sorted(c) for c in F_imgs if c <= S16set]
# null vectors of each zigzag copy inside S16, extended by zero, are in ker W_S16(r)?
zig_null_in_kernel = []
for c in zig_in_S16:
    cl = list(c)
    Mz = [[(e if hasattr(e, 'iszero') else K.el([e])) for e in row] for row in W_sub(cl, sr)]
    nz = nullspace(Mz)
    ok = len(nz) == 1
    if ok:
        v = {cl[i]: nz[0][i] for i in range(len(cl))}
        full = [v.get(x, K.zero()) for x in S16]
        resid = [sum((M[i][j] * full[j] for j in range(len(S16))), K.zero()) for i in range(len(S16))]
        ok = all(_iszero(x) for x in resid)
        zsum = sum(nz[0][1:], nz[0][0])
        zig_null_in_kernel.append({'copy': cl, 'null_in_ker_W_S16(r)': ok, 'null_sum_zero': _iszero(zsum)})
det_zig_ok = True
for s in [Fr(j, 13) for j in range(-12, 13)]:
    Mz = W_sub(zig, s)
    # det by exact elimination
    from geometry_adv_lib import solve  # noqa: E402,F401
    A_ = [list(rw) for rw in Mz]
    d = Fr(1)
    n = len(A_)
    for c in range(n):
        piv = next((rr for rr in range(c, n) if A_[rr][c] != 0), None)
        if piv is None:
            d = Fr(0)
            break
        if piv != c:
            A_[c], A_[piv] = A_[piv], A_[c]
            d = -d
        d *= A_[c][c]
        for rr in range(c + 1, n):
            if A_[rr][c] != 0:
                f = Fr(A_[rr][c]) / A_[c][c]
                A_[rr] = [x - f * y for x, y in zip(A_[rr], A_[c])]
    det_zig_ok &= d == (s ** 4 - s ** 3 + s ** 2 + s - 1) * (s ** 4 + s ** 3 + s ** 2 - s - 1)
# the S16 branch: valid strict local minimum just below r, kernel at r, states that the null directions remove
z, p, m = kkt_exact(S16, Fr(66099, 100000))
sl = slacks_exact(S16, p, m, Fr(66099, 100000), 2)
C = {'S16': S16, 'copies_of_F_in_S16': F_in_S16, 'copies_of_zigzag_in_S16': zig_in_S16, 'kernel_dim_W_S16(r)': len(ns),
     'rank_W_S16(r)': rank(M), 'null_sums_zero': [_iszero(sum(v[1:], v[0])) for v in ns], 'zigzag_nulls': zig_null_in_kernel,
     'zigzag_det_equals_F_det': det_zig_ok, 'S16_valid_strict_local_min_at_0.66099': min(p) > 0 and min(sl.values()) > 0 and inertia(W_sub(S16, Fr(66099, 100000))) == (16, 0, 0),
     'event_states_(0,4),(4,5)_on_zigzags': [any(x in c for c in zig_in_S16) for x in [(0, 4), (4, 5)]]}
print('(C) G-28 attribution:', C)
OUT['C_G28_attribution'] = C

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_counterexamples.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print('wrote geometry_adv_counterexamples.json')
