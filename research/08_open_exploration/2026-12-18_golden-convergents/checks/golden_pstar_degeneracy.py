#!/usr/bin/env python3
"""Exact check (arithmetic in Q(sqrt5)) that the n = 3 record point p* degenerates at s = 1/phi: the KKT matrix W_SS on
p*'s 87-state support loses rank there, and its null space is spanned by vectors living on 4-path fibers (two
coordinates fixed, the third running over 4 consecutive vertices of C7), the same 4-path block whose determinant has
the factor s^2 + s - 1. Also prints lambda_min(K_T) just below 1/phi (it vanishes linearly)."""
import itertools

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
K = sp.QQ.algebraic_field(sp.sqrt(5))
sv = K.from_sympy((sp.sqrt(5) - 1) / 2)
pw = [K.one, sv, sv * sv, sv * sv * sv]
X = list(itertools.product(range(7), repeat=3))


def w(i, j):
    a = 0
    for u, v in zip(X[i], X[j]):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return K.zero
    return pw[a]


M = DomainMatrix([[w(i, j) for j in S87] for i in S87], (87, 87), K)
print('rank W_SS at s = 1/phi (exact):', M.rank(), 'of 87')
sup = set(S87)
fibers = []
for fixed_axes in itertools.combinations(range(3), 2):
    free = [ax for ax in range(3) if ax not in fixed_axes][0]
    for vals in itertools.product(range(7), repeat=2):
        for start in range(7):
            run = [(start + k) % 7 for k in range(4)]
            states = []
            for r in run:
                x = [0, 0, 0]
                x[fixed_axes[0]], x[fixed_axes[1]], x[free] = vals[0], vals[1], r
                states.append(X.index(tuple(x)))
            if all(st in sup for st in states):
                vec = [K.zero] * 87
                coef = [K.one, -K.from_sympy((1 + sp.sqrt(5)) / 2), K.from_sympy((1 + sp.sqrt(5)) / 2), -K.one]
                for st, c in zip(states, coef):
                    vec[S87.index(st)] = c
                if all(v == K.zero for v in (M * DomainMatrix([[c] for c in vec], (87, 1), K)).to_list()[i][0:1] for i in range(87)) if False else \
                        all(r[0] == K.zero for r in (M * DomainMatrix([[c] for c in vec], (87, 1), K)).to_list()):
                    fibers.append(tuple(X[st] for st in states))
print('4-path fibers in the support whose path vector (1, -phi, phi, -1) is an exact null vector:', len(fibers))
for f in fibers:
    print('  ', f)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
for d in (1e-3, 1e-4, 1e-5):
    s = (5 ** 0.5 - 1) / 2 - d
    W1 = np.eye(7) + s * A7
    Ws = np.kron(np.kron(W1, W1), W1)[np.ix_(S87, S87)]
    z = np.linalg.solve(Ws, np.ones(87))
    sq = np.sqrt(z / z.sum())
    Mm = sq[:, None] * Ws * sq[None, :] * z.sum()
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(87)[:, :86]]))
    lm = np.linalg.eigvalsh(Q[:, 1:].T @ Mm @ Q[:, 1:])[0]
    print('1/phi - %.0e: lambda_min(K_T) = %.4e = %.4f x distance' % (d, lm, lm / d))
