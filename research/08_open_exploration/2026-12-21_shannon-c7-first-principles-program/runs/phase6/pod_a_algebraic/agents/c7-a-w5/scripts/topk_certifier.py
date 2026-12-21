#!/usr/bin/env python3
"""Exact rational/Sturm certifier for the top-k singular-value product
conjecture for d-representations of C7.

For rational M (7d x 7d):
  * verify exact structure (M_vv=I_d, non-edge blocks 0);
  * compute exact rational rank factorization; intervals for all nonzero
    singular values via exact charpoly/Sturm of K (sharp_certifier);
  * k = ceil(7d/2); top-k product bounds:
      lower: product of k largest lower endpoints (0 if rank<k);
      upper: product of k largest upper endpoints;
    certify product >=1 (lower>=1) or <1 (upper<1), or report interval containing 1.
All arithmetic Fraction; no floats in bounds.
"""
import sys, os, json
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sharp_certifier as sc


def topk_interval(M, d, k=None, bits=60):
    ok, why = sc.verify_structure(M, d)
    if not ok:
        return {'valid_structure': False, 'reason': why}
    if k is None:
        k = (7 * d + 1) // 2
    sv = sc.sv_eigen_intervals(M, bits=bits)
    r = sv['rank']
    iv = sv['sv_intervals']
    # interval endpoints already Fractions; sort lower and upper independently
    lows = sorted(a for a, b in iv)
    highs = sorted(b for a, b in iv)
    if r < k:
        lo = F(0); hi = F(0)
    else:
        lo = F(1); hi = F(1)
        for a in lows[r - k:]: lo *= a
        for b in highs[r - k:]: hi *= b
    return {
        'valid_structure': True, 'd': d, 'k': k, 'rank': r,
        'product_lower': lo, 'product_upper': hi,
        'product_lower_float': float(lo), 'product_upper_float': float(hi),
        'contains_1': bool(lo <= 1 <= hi),
        'certified_ge_1': bool(lo >= 1),
        'certified_below_1': bool(hi < 1),
        'sv_intervals_float': [(float(a), float(b)) for a, b in iv],
        'n_sv': len(iv),
    }


def N7_F():
    N = [[F(0)] * 14 for _ in range(14)]
    for i in range(7):
        a = 2 * i; b = 2 * ((i + 1) % 7) + 1
        N[a][a] = N[b][b] = N[a][b] = N[b][a] = F(1)
    return N


def identity_F(d):
    n = 7 * d
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def split_clique_F(k):
    """d=2: N7 with k matched pairs split to two diagonal ones."""
    M = [[F(0)] * 14 for _ in range(14)]
    for v in range(7):
        M[2 * v][2 * v] = F(1); M[2 * v + 1][2 * v + 1] = F(1)
    for i in range(7 - k):
        a = 2 * i; b = 2 * ((i + 1) % 7) + 1
        M[a][b] = F(1); M[b][a] = F(1)
    return M


def tI_F(d, t):
    """d-representation M = I_{7d} + t A(C7) tensor I_d; offdiag block t I_d."""
    n = 7 * d
    M = [[F(0)] * n for _ in range(n)]
    for v in range(7):
        for a in range(d):
            M[v * d + a][v * d + a] = F(1)
    for i in range(7):
        j = (i + 1) % 7
        for a in range(d):
            M[i * d + a][j * d + a] = t
            M[j * d + a][i * d + a] = t
    return M


if __name__ == '__main__':
    for label, M, d in [('identity_d1', identity_F(1), 1), ('identity_d2', identity_F(2), 2),
                        ('identity_d3', identity_F(3), 3), ('N7_d2', N7_F(), 2)]:
        r = topk_interval(M, d, bits=45)
        print(label, {k: v for k, v in r.items() if k != 'sv_intervals_float'})
