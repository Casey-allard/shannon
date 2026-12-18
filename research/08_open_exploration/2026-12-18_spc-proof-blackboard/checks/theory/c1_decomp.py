#!/usr/bin/env python3
"""Theory seat: coordinate (tensorization-defect) decomposition of C1 on known n = 3 KKT points.

Definitions: W4_C1N3 section 1.  For a KKT point p on support S (W_SS p = m 1),
  q(x,y) = p_x p_y W_xy / m,  a = sum_i a_i with a_i = 1[x_i ~ y_i],  h_i(x) = E_q[a_i | X = x],
  E_i = E_q[a_i],  u_i = h_i - E_i,  u = sum_i u_i,  K_xy = p_y W_xy / m.
Exact algebraic identity checked here (derived in seats/theory.md):
  C1 = S_self - X,   S_self = 4 Var_p(h) - 2 <u,Ku>_p + sum_i E_i^2  (>= 2 Var_p(h) + sum_i E_i^2 > 0),
                     X      = 2 sum_{i<j} Cov_q(a_i, a_j)             (cross-coordinate conflict covariance).
So C1 < 0 can only come from positively correlated conflicts across coordinates under the replica law q.
Also: the optimal-additive residual R_int = Var_q(a) - 2 <u,(I+K)^{-1}u>_p and the bound
  C1 = E - R_int + 2 sum_j c_j^2 g(lambda_j),  g(l) = (1 + l - l^2)/(1 + l) in [1/2, 1].
Usage: c1_decomp.py out.json [s]
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'c1_decomp_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
HERE = Path(__file__).resolve().parent
SPC = HERE.parents[2] / '2026-12-18_subproduct-c1-conjecture' / 'checks'

A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)
ONES = np.ones((7, 7))
ADJ = []                     # ADJ[i][x,y] = 1[x_i ~ y_i], coordinate 0 = most significant base-7 digit
for k in range(3):
    f = [A7 if t == k else ONES for t in range(3)]
    ADJ.append(np.kron(np.kron(f[0], f[1]), f[2]))
ADJ = np.array(ADJ)
COMPAT = (W > 0)


def kkt(S, Wm=W, N=343, maxit=400):
    S = set(S)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(Wm[np.ix_(idx, idx)], np.ones(len(idx)))
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = Wm @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist())
    return None


def m1_point():
    best = None
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            r_ = kkt(S_, W1, 7)
            if r_ is not None and (best is None or r_[1] < best[1] - 1e-15):
                best = r_
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
p1, M1, _ = m1_point()
p2, M2, _ = kkt(S20, W2, 49)
T = M1 * M2


def stats(p):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    K = Ws * ps[None, :] / m
    A = ADJ[:, S][:, :, S]                                   # (3, k, k)
    a = A.sum(0)
    E_i = np.array([(Q * A[i]).sum() for i in range(3)])
    E = E_i.sum()
    h_i = np.array([(Ws * A[i]) @ ps / m for i in range(3)])  # (3, k)
    u_i = h_i - E_i[:, None]
    u = u_i.sum(0)
    covp = np.array([[(ps * u_i[i] * u_i[j]).sum() for j in range(3)] for i in range(3)])
    Ku = np.array([K @ u_i[i] for i in range(3)])
    kmat = np.array([[(ps * u_i[i] * Ku[j]).sum() for j in range(3)] for i in range(3)])
    covq = np.array([[(Q * A[i] * A[j]).sum() - E_i[i] * E_i[j] for j in range(3)] for i in range(3)])
    Vh = covp.sum()
    Kuu = kmat.sum()
    varq = (Q * a * a).sum() - E ** 2
    R = a - (u + E)[:, None] - (u + E)[None, :] + E          # r = a - h(X) - h(Y) + E
    var_r = (Q * R * R).sum()
    C1 = 2 * Vh + E - var_r
    S_self = 4 * Vh - 2 * Kuu + (E_i ** 2).sum()
    X = 2 * (covq[0, 1] + covq[0, 2] + covq[1, 2])
    # spectral data of K on the p-weighted space
    sq = np.sqrt(ps)
    M = sq[:, None] * Ws * sq[None, :] / m                  # symmetric, similar to K
    lam, V = np.linalg.eigh(M)
    c = V.T @ (sq * u)                                      # c_j = <u, psi_j>_p
    top = np.argmax(np.abs(V.T @ sq))                       # constant eigenvector (lambda = 1)
    mask = np.ones(len(lam), bool)
    mask[top] = False
    lam_T_min = lam[mask].min()
    finv = c ** 2 / (1 + lam)
    R_int = varq - 2 * finv.sum()
    g = (1 + lam - lam ** 2) / (1 + lam)
    C1_via_Rint = E - R_int + 2 * (c ** 2 * g).sum()
    # q-law of the conflict count a and of the conflict pattern
    pa = [float((Q * (a == k)).sum()) for k in range(4)]
    # conditional cross-energies by coordinate: G_i(x,y) = <q_x, W2 q_y> / m2, q_x = law of other coords given x_i = x
    P3 = p.reshape(7, 7, 7)
    split = []
    for i in range(3):
        Pi = np.moveaxis(P3, i, 0).reshape(7, 49)          # rows: value of coordinate i; cols: other two coords
        pi = Pi.sum(1)
        pc = Pi.sum(0)
        G = (Pi @ W2 @ Pi.T)                                 # = p_i(x) p_i(y) <q_x, W2 q_y>
        with np.errstate(invalid='ignore', divide='ignore'):
            Gn = G / np.outer(pi, pi) / M2
        adj_pairs = [(x, y) for x in range(7) for y in range(7) if A7[x, y] and pi[x] > 0 and pi[y] > 0]
        wsum = sum(pi[x] * pi[y] for x, y in adj_pairs)
        G_adj = sum(pi[x] * pi[y] * Gn[x, y] for x, y in adj_pairs) / wsum if wsum > 0 else float('nan')
        G_diag_min = min(Gn[x, x] for x in range(7) if pi[x] > 0)
        split.append({'coord': i, 'e_marg1_over_m1': float(pi @ W1 @ pi / M1), 'e_marg2_over_m2': float(pc @ W2 @ pc / M2),
                      'prod_marg_over_m': float((pi @ W1 @ pi) * (pc @ W2 @ pc) / m),
                      'G_adj_mean_over_m2': float(G_adj), 'G_diag_min_over_m2': float(G_diag_min),
                      'marg1': [float(t) for t in pi]})
    return {'support': len(S), 'm': float(m), 'm_over_T': float(m / T), 'E': float(E), 'E_i': E_i.tolist(), 'Vh': float(Vh),
            'Kuu': float(Kuu), 'Var_q_a': float(varq), 'Var_r': float(var_r), 'C1': float(C1), 'Theta': float(2 * Vh - (varq - E)),
            'S_self': float(S_self), 'X_cross': float(X), 'C1_identity_residual': float(C1 - (S_self - X)),
            'covq': covq.tolist(), 'covp_h': covp.tolist(), 'K_cross': kmat.tolist(),
            'R_int': float(R_int), 'C1_via_Rint_residual': float(C1 - C1_via_Rint), 'E_plus_Vh_minus_Rint': float(E + Vh - R_int),
            'lam_min_KT': float(lam_T_min), 'q_law_a': pa, 'split': split}


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S85 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301, 302, 303, 306, 318, 320, 321,
       325, 327, 330, 335, 337, 338, 339, 342]
S83 = [9, 11, 22, 38, 40, 45, 47, 49, 53, 60, 62, 72, 73, 74, 76, 84, 85, 89, 90, 96, 100, 113, 121, 122, 129, 136, 151, 152,
       153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 222, 223, 227, 238, 240, 253, 254,
       255, 257, 262, 267, 271, 272, 274, 278, 279, 286, 289, 290, 291, 293, 301, 302, 303, 306, 318, 319, 320, 321, 325, 326,
       328, 330, 335, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]

points = {}
for name, S in (('pstar_S87', S87), ('B_S85', S85), ('N85_S83', S83), ('witness_S62', S62), ('S65', S65)):
    r = kkt(S)
    points[name] = r[0]
points['product_p1xp2'] = np.kron(p1, p2)
src = SPC / ('spc2_out.json' if abs(s - 0.6) < 1e-12 else 'spc615_out.json')
if src.exists() and (abs(s - 0.6) < 1e-12 or abs(s - 0.615) < 1e-12):
    d = json.loads(src.read_text())
    for k, e in enumerate(d['sub']):
        r = kkt(e['end_support'])
        if r is not None:
            points['subT_end_%02d' % k] = r[0]
res = {'s': s, 'm1': M1, 'm2': M2, 'T': T, 'points': {}}
for name, p in points.items():
    st = stats(p)
    res['points'][name] = st
    print('%-16s |S|=%3d m/T=%.6f C1=%+.5f S_self=%.5f X=%+.5f (resid %.1e) E=%.4f Vh=%.4f Kuu=%.4f  q(a=0..3)=%s  E+Vh-Rint=%+.4f lamT=%.2e'
          % (name, st['support'], st['m_over_T'], st['C1'], st['S_self'], st['X_cross'], st['C1_identity_residual'], st['E'],
             st['Vh'], st['Kuu'], ' '.join('%.3f' % v for v in st['q_law_a']), st['E_plus_Vh_minus_Rint'], st['lam_min_KT']), flush=True)
OUT.write_text(json.dumps(res, indent=1) + '\n')
