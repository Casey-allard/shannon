#!/usr/bin/env python3
"""Wedge C C1: claw-free/regular Viennot P_4 -> W32.3 gate check.

P_n(G) = coefficient of p^n in p Z_G'(-p)/Z_G(-p), Z_G = independence polynomial.
Facts checked: P_n(empty graph on m vertices) = m for all n, so any MONOTONE normalisation F with
F(P_n(G)) >= alpha(G) must have F(m) >= m on empty graphs; and P_n(G) >= |V(G)| (n stacked copies
of one vertex form a pyramid), so F(P_n(C_5)) >= F(5) >= 5 > sqrt(5): C_5 gate FAILS for every
monotone normalisation of P_n at fixed n.  Root-normalised P_n^{1/n} -> 1/p_1 is unsound on empty
graphs (m^{1/n} < m).  Prints P_1..P_6 for C_5, C_7, C_7^c, K_1, empty_m.
"""
import itertools
from fractions import Fraction

def indep_poly(n, adj):
    c = [0]*(n+1)
    for mask in range(1 << n):
        ok = True
        vs = [i for i in range(n) if mask >> i & 1]
        for a, b in itertools.combinations(vs, 2):
            if adj(a, b): ok = False; break
        if ok: c[len(vs)] += 1
    return c

def viennot(c, N=6):
    # Z(x) = sum c_k x^k ; compute -p Z'(-p)/Z(-p) as power series in p
    Zm = [Fraction(c[k]*(-1)**k) for k in range(len(c))] + [Fraction(0)]*N      # Z(-p)
    dZ = [Fraction((k+1)*c[k+1]*(-1)**k) for k in range(len(c)-1)] + [Fraction(0)]*(N+1)  # Z'(-p)
    # q = Z'(-p)/Z(-p)
    q = []
    for k in range(N):
        s = dZ[k] - sum(Zm[j]*q[k-j] for j in range(1, k+1))
        q.append(s/Zm[0])
    # -p * q(p)  -> coefficient of p^{n} is -q[n-1] ... sign: -p Z'(-p)/Z(-p)
    return [int(qq) if qq.denominator == 1 else qq for qq in q[:N]]  # = p Z'(-p)/Z(-p) (positive pyramid counts)

cyc = lambda n: (lambda a, b: (a-b) % n in (1, n-1))
graphs = {"K1": (1, lambda a, b: False), "empty5": (5, lambda a, b: False),
          "C5": (5, cyc(5)), "C7": (7, cyc(7)),
          "C7c": (7, lambda a, b: a != b and (a-b) % 7 not in (1, 6))}
for name, (n, adj) in graphs.items():
    P = viennot(indep_poly(n, adj))
    print(f"{name:7s} P_1..P_6 = {P}   P_4^(1/4)={float(P[3])**0.25:.4f}")
print("sqrt5=2.2361  theta(C7)=3.3177  W32.3 window for C7c: (2.1099, 2.2361]")
