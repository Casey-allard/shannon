#!/usr/bin/env python3
"""Exact evaluation of the C1 statistics at the published Wave-6 p* point (n=3, s=3/5).

Data copied from WAVE6/W6_B3.md section 2.1.  It is an exact rational KKT point on 87 states with
m_* = 2218112/77998197, strictly lower than the B value.  This script uses Fraction arithmetic
throughout; it proves C1(p*)>0 (and Theta(p*)>0), not any global-minimality statement.
"""
from fractions import Fraction as F
import numpy as np

S = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
n = [17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200, 17329000, 433225, 433225, 13995880, 433225, 433225, 17329000, 433225, 13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880, 17744896, 17329000, 433225, 433225, 433225, 433225, 17329000, 17329000, 433225, 433225, 13995880, 13995880, 5555200, 433225, 9840640, 9840640, 5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880, 5555200, 5555200, 17329000, 5555200, 17329000, 433225, 433225, 13995880, 7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600, 7694080, 10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000, 433225, 433225, 7694080, 3577600, 9840640, 978250, 4332250, 9840640, 2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640]
assert len(S) == len(n) == 87
D = sum(n)
assert D == 623985576
# one-coordinate integer matrix 5 W_1 = 5 I + 3 A(C7)
A = np.zeros((7, 7), dtype=np.int64)
for i in range(7):
    A[i, (i + 1) % 7] = 1
    A[i, (i - 1) % 7] = 1
W1i = 5 * np.eye(7, dtype=np.int64) + 3 * A
M_full = np.kron(np.kron(W1i, W1i), W1i)  # = 125 W, integer 343x343
M = M_full[np.ix_(S, S)]
# 0-based base-7 lexicographic digits (ordering of coordinates does not affect a or the product)
X = np.array([(i // 49, (i // 7) % 7, i % 7) for i in S], dtype=np.int64)
aa = np.zeros((87, 87), dtype=np.int64)
for k in range(3):
    aa += A[np.ix_(X[:, k], X[:, k])]
assert aa.max() == 3 and aa.min() == 0

m_num, m_den = 2218112, 77998197
P = [F(x, D) for x in n]
# exact p^T W p
quad = sum(n[i] * int(M[i, j]) * n[j] for i in range(87) for j in range(87))
m = F(quad, 125 * D * D)
assert m == F(m_num, m_den), (m, F(m_num, m_den))

# q_ij = p_i p_j W_ij / m exactly
q = [[P[i] * P[j] * F(int(M[i, j]), 125) / m for j in range(87)] for i in range(87)]
assert sum(map(sum, q)) == 1
E = sum(q[i][j] * int(aa[i, j]) for i in range(87) for j in range(87))
h = [sum(q[i][j] * int(aa[i, j]) for j in range(87)) / P[i] for i in range(87)]
Vh = sum(P[i] * (h[i] - E) ** 2 for i in range(87))
Var = sum(q[i][j] * int(aa[i, j]) ** 2 for i in range(87) for j in range(87)) - E * E
Varr = sum(q[i][j] * (F(int(aa[i, j])) - h[i] - h[j] + E) ** 2 for i in range(87) for j in range(87))
Theta = 2 * Vh - (Var - E)
C1 = 2 * Vh + E - Varr
print('m =', m, '=', float(m))
print('E =', float(E), 'Vh =', float(Vh), 'Var =', float(Var), 'Varr =', float(Varr))
print('Theta =', float(Theta), 'C1 =', float(C1))
print('C1 > 0 exactly:', C1 > 0, ' Theta > 0 exactly:', Theta > 0)
assert C1 > 0 and Theta > 0
print('C1 numerator/denominator digits:', len(str(C1.numerator)), len(str(C1.denominator)))