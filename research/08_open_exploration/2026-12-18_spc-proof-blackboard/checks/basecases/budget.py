#!/usr/bin/env python3
"""The multi-adjacency budget of C1 at the base cases and at the recorded n = 3 points (float64 diagnostic).

Exact identities (any n, any KKT point): with a = a_1 + ... + a_n (a_i = 1 if x_i ~ y_i),
    Var_q(a) - E = E_q[a(a-1)] - E^2,   so   C1 = [2 Vh + 2 Gamma] + E^2 - E_q[a(a-1)],
Gamma = E_q[(h(X)-h(Y))^2] / 2 >= 0. Only the multi-adjacency mass E_q[a(a-1)] = 2 sum_{i<j} q(a_i = a_j = 1)
can make C1 negative. At n = 1 it vanishes, hence C1 >= E^2 > 0 at every KKT point. Equivalently, with
h_i = E_q[a_i | X], e_i = E_q[a_i] and kappa = sum_{i != j} E_p[Cov_q(a_i, a_j | X)],
    Theta = Vh + sum_i (Var_p(h_i) + e_i^2) - kappa,   C1 = Theta + 2 Gamma,
so the only negative term is the conditional cross-coordinate covariance kappa (zero at product points).
This script tabulates q_t = q(a = t), E, 2Vh, 2Gamma, E^2, E_q[a(a-1)] and C1 for: the n = 1 minimiser, every
n = 2 class in n2_s0.6_exact.json, and the n = 3 points p* (S87), the W6 witness (S62), the S65 point and the best
product p1 x p2 (s = 3/5). Usage: budget.py n2_exact.json out.json
"""
import json
import sys
from pathlib import Path

import numpy as np

s = 0.6
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7


def setup(n):
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    COORD = []
    for i in range(n):
        M = np.ones((1, 1))
        for j in range(n):
            M = np.kron(M, A7 if j == i else np.ones((7, 7)))
        COORD.append(M)
    return W, COORD


def kkt_point(W, S):
    S = sorted(S)
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    p = np.zeros(len(W))
    p[S] = z / z.sum()
    assert p[S].min() > 0
    m = p @ W @ p
    sl = W @ p - m
    assert np.abs(sl[S]).max() < 1e-12 and np.delete(sl, S).min() > 0
    return p, m


def budget(W, COORD, p, n):
    S = np.flatnonzero(p > 0)
    ADJ = sum(COORD)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Q * As).sum(axis=1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    grad = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - (Q * R * R).sum()
    multi = (Q * As * (As - 1)).sum()
    qt = [float((Q * (np.abs(As - t) < 1e-9)).sum()) for t in range(n + 1)]
    assert abs(C1 - (2 * Vh + grad + E * E - multi)) < 1e-12
    # per-coordinate pieces and the conditional cross-coordinate covariances kappa_ij = E_p[Cov_q(a_i, a_j | X)]
    Ai = [C[np.ix_(S, S)] for C in COORD]
    hi = [(Q * A).sum(axis=1) / ps for A in Ai]
    ei = [float((Q * A).sum()) for A in Ai]
    vi = [float((ps * (h_ - e_) ** 2).sum()) for h_, e_ in zip(hi, ei)]
    kap = 0.0
    for i in range(n):
        for j in range(n):
            if i != j:
                both = (Q * Ai[i] * Ai[j]).sum(axis=1) / ps
                kap += float((ps * (both - hi[i] * hi[j])).sum())
    Theta = 2 * Vh + E * E - multi
    assert abs(Theta - (Vh + sum(vi) + sum(e_ * e_ for e_ in ei) - kap)) < 1e-12
    return dict(m=float(m), k=int(len(S)), q_t=qt, E=float(E), twoVh=float(2 * Vh), twoGamma=float(grad),
                E2=float(E * E), multi=float(multi), C1=float(C1), Theta=float(Theta),
                multi_over_rest=float(multi / (2 * Vh + grad + E * E)),
                kappa=kap, pos_part=float(Vh + sum(vi) + sum(e_ * e_ for e_ in ei) + grad),
                kappa_over_pos=float(kap / (Vh + sum(vi) + sum(e_ * e_ for e_ in ei) + grad)))


out = {}
W, ADJ = setup(1)
p1, _ = kkt_point(W, [0, 1, 2, 3, 5])
out['n1_p1'] = budget(W, ADJ, p1, 1)

W, ADJ = setup(2)
n2 = json.loads(Path(sys.argv[1]).read_text())['classes']
rows = []
for c in n2:
    p, _ = kkt_point(W, c['support'])
    rows.append(budget(W, ADJ, p, 2))
out['n2_classes'] = rows
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
p2, _ = kkt_point(W, S20)
out['n2_p2'] = budget(W, ADJ, p2, 2)

W3, ADJ3 = setup(3)
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
for name, S in (('n3_pstar_S87', S87), ('n3_witness_S62', S62), ('n3_S65', S65)):
    p, _ = kkt_point(W3, S)
    out[name] = budget(W3, ADJ3, p, 3)
out['n3_product_p1xp2'] = budget(W3, ADJ3, np.kron(p1, p2), 3)

for key in ('n1_p1', 'n2_p2', 'n3_pstar_S87', 'n3_product_p1xp2', 'n3_witness_S62', 'n3_S65'):
    b = out[key]
    print('%-18s m=%.10f k=%3d q_t=%s E=%.4f 2Vh=%.4f 2Gam=%.4f E^2=%.4f multi=%.4f C1=%+.5f multi/rest=%.4f '
          'kappa=%.4f kappa/pos=%.4f'
          % (key, b['m'], b['k'], ['%.4f' % v for v in b['q_t']], b['E'], b['twoVh'], b['twoGamma'], b['E2'],
             b['multi'], b['C1'], b['multi_over_rest'], b['kappa'], b['kappa_over_pos']))
r = out['n2_classes']
print('n = 2 classes: %d; max multi/rest = %.4f; max q_2 = %.4f; min C1 = %.5f; max kappa = %.4f; max kappa/pos = %.4f'
      % (len(r), max(b['multi_over_rest'] for b in r), max(b['q_t'][2] for b in r), min(b['C1'] for b in r),
         max(b['kappa'] for b in r), max(b['kappa_over_pos'] for b in r)))
Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
