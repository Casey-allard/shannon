#!/usr/bin/env python3
"""Exact integer certificate for the clique-partition d=2 representation of C_q
(q odd) and rigorous rational interval bounds for G_p(C_q) <= (q/2) 2^p.

N_q = sum_i 1_{P_i} 1_{P_i}^T, P_i={(i,0),(i+1,1)}.
Verified with Python integer arithmetic:
  * block vv = I_2 for all v (d-representation diagonal condition)
  * block uv = 0 for all ordered non-edges of C_q (u != v)
  * N_q is symmetric integer, N_q^2 = 2 N_q, trace N_q = 2q
  => eigenvalues in {0,2}; trace=2q => q eigenvalues equal 2; rank=q.
For rational p=r/s>0, rigorous rational intervals for 2^{r/s} are computed
with integer nth-root arithmetic; hence rigorous intervals for G_p(C_q).
"""
import json
import os
import sys
from fractions import Fraction

OUT = sys.argv[1] if len(sys.argv) > 1 else None


def clique_matrix(q):
    N = [[0] * (2 * q) for _ in range(2 * q)]
    for i in range(q):
        a = 2 * i
        b = 2 * ((i + 1) % q) + 1
        N[a][a] = 1
        N[b][b] = 1
        N[a][b] = 1
        N[b][a] = 1
    return N


def verify(q):
    N = clique_matrix(q)
    n = 2 * q
    # symmetry
    sym = all(N[i][j] == N[j][i] for i in range(n) for j in range(n))
    # diagonal blocks I_2
    diag_ok = True
    for v in range(q):
        for a in range(2):
            for b in range(2):
                want = 1 if a == b else 0
                diag_ok &= (N[2 * v + a][2 * v + b] == want)
    # non-edge blocks zero
    nonedge_ok = True
    for u in range(q):
        for v in range(q):
            if u == v:
                continue
            if (u - v) % q not in (1, q - 1):  # non-edge of C_q
                for a in range(2):
                    for b in range(2):
                        nonedge_ok &= (N[2 * u + a][2 * v + b] == 0)
    # integer products N^2 and 2N
    N2 = [[sum(N[i][k] * N[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    id_ok = all(N2[i][j] == 2 * N[i][j] for i in range(n) for j in range(n))
    tr = sum(N[i][i] for i in range(n))
    return dict(q=q, symmetric=bool(sym), diag_blocks_I2=bool(diag_ok),
                nonedges_zero=bool(nonedge_ok), N_squared_equals_2N=bool(id_ok),
                trace=int(tr), rank_exact=q if id_ok else None)


def iroot(n, k):
    """floor(n^(1/k)) for integer n>=0, k>=1, exact integer arithmetic."""
    if n < 2:
        return n
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def pow2_interval(r, s, bits=90):
    """Rigorous [lo,hi] Fractions with lo <= 2^(r/s) <= hi, width 2^-bits."""
    assert r >= 0 and s > 0
    N = 1 << (r + s * bits)
    k = iroot(N, s)
    den = 1 << bits
    return Fraction(k, den), Fraction(k + 1, den)


def main():
    ps = [Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(1, 20),
          Fraction(1, 10), Fraction(1, 5), Fraction(3, 10), Fraction(1, 2),
          Fraction(7, 10), Fraction(9, 10), Fraction(19, 20)]
    certs = [verify(q) for q in (5, 7)]
    bounds = {}
    for q in (5, 7):
        rows = {}
        for p in ps:
            lo2, hi2 = pow2_interval(p.numerator, p.denominator, bits=90)
            lo = Fraction(q, 2) * lo2
            hi = Fraction(q, 2) * hi2
            rows[str(p)] = dict(p_float=float(p),
                                lower_2pow=str(lo2), upper_2pow=str(hi2),
                                upper_Gp_lo=str(lo), upper_Gp_hi=str(hi),
                                upper_Gp_lo_float=float(lo), upper_Gp_hi_float=float(hi),
                                width=float(hi - lo))
        bounds[f"C{q}"] = rows
    out = dict(certificates=certs, bounds=bounds)
    for c in certs:
        print(c)
    print("C7 upper bound intervals (q/2)*2^p, p=r/s:")
    for p in ps:
        r = bounds["C7"][str(p)]
        print(f"  p={str(p):>6} : [{r['upper_Gp_lo_float']:.10f}, {r['upper_Gp_hi_float']:.10f}]"
              f"  width={r['width']:.1e}")
    if OUT:
        with open(OUT, "w") as f:
            json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
