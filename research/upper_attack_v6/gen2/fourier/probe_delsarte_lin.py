#!/usr/bin/env python3
"""Exact Delsarte / Lovasz LP bound on linear independent sets V <= F_7^d in C_7^d!
Uses the exact fact that F_7^*-invariance of V forces:
  V cap ({0,+-1}^d cup {0,+-2}^d cup {0,+-3}^d) = {0},
AND the dual W = V^perp is ALSO F_7^*-invariant (cyclic symmetry on (n1,n2,n3))!
"""
import math, itertools
import numpy as np
from scipy.optimize import linprog

pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))

# 1D D_7 character table on classes {0, +-1, +-2, +-3}:
# K_1[w_cls, x_cls] = sum_{x in x_cls} cos(2*pi * w_rep * x / 7)
# where reps are 0, 1, 2, 3 and sizes are 1, 2, 2, 2.
SIZES = [1, 2, 2, 2]
K1 = np.zeros((4, 4), dtype=np.float64)
for w in range(4):
    for x in range(4):
        if x == 0:
            K1[w, x] = 1.0
        else:
            K1[w, x] = 2.0 * math.cos(2 * pi * w * x / 7)

def build_krawtchouk(d):
    # All compositions (n0, n1, n2, n3) summing to d
    orbs = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                orbs.append((n0, n1, n2, n3))
    orb_idx = {o: i for i, o in enumerate(orbs)}
    M = len(orbs)

    # Group orbs by F_7^* cyclic orbits of (n1, n2, n3):
    # scaling by 2 sends (n1, n2, n3) -> (n3, n1, n2) [wait: 2*1=2, 2*2=4=-3, 2*3=6=-1 -> new_n1=n3, new_n2=n1, new_n3=n2!]
    cyc_orbs = []
    orb_to_cyc = {}
    for o in orbs:
        n0, n1, n2, n3 = o
        c1 = (n0, n1, n2, n3)
        c2 = (n0, n3, n1, n2)
        c3 = (n0, n2, n3, n1)
        rep = min(c1, c2, c3)
        if rep not in orb_to_cyc:
            orb_to_cyc[rep] = len(cyc_orbs)
            cyc_orbs.append(sorted(set([c1, c2, c3])))
        orb_to_cyc[o] = orb_to_cyc[rep]

    # Compute exact multinomial character matrix between (n0,n1,n2,n3) orbits using DP over d steps!
    # Wait: even simpler! For fixed w_orb = (m0,m1,m2,m3), the generating function over x_orb is:
    # sum_{x_orb} K[w_orb, x_orb] y0^n0 y1^n1 y2^n2 y3^n3 = prod_{a=0}^3 (sum_{b=0}^3 K1[a,b] y_b)^{m_a}
    # Computing the polynomial product for each cyclic representative w_rep takes < 0.05s for d<=13!
    C = len(cyc_orbs)
    # Index each (n0,n1,n2,n3) quickly
    # Multiply polynomials in 4 vars of total degree d via numpy 3D array [n1, n2, n3] with n1+n2+n3 <= d
    def poly_mul_linear(poly, coeffs, cur_deg):
        # poly has shape (cur_deg+1, cur_deg+1, cur_deg+1) indexed by (n1, n2, n3)
        # multiply by (c0 + c1*y1 + c2*y2 + c3*y3)
        nd = cur_deg + 1
        out = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.float64)
        out[:nd, :nd, :nd] += coeffs[0] * poly
        out[1:nd+1, :nd, :nd] += coeffs[1] * poly
        out[:nd, 1:nd+1, :nd] += coeffs[2] * poly
        out[:nd, :nd, 1:nd+1] += coeffs[3] * poly
        return out

    # Precompute powers P_a(k) = (sum_b K1[a,b] y_b)^k? Even faster: just build for each cyc rep!
    K_cyc = np.zeros((C, C), dtype=np.float64)
    cyc_sizes = np.zeros(C, dtype=np.float64)
    fact = [math.factorial(i) for i in range(d + 1)]
    for ci, members in enumerate(cyc_orbs):
        for (n0, n1, n2, n3) in members:
            sz = (fact[d] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (2 ** (n1 + n2 + n3))
            cyc_sizes[ci] += sz

    for wi, w_members in enumerate(cyc_orbs):
        m0, m1, m2, m3 = w_members[0]
        poly = np.array([[[1.0]]])
        deg = 0
        for a, cnt in enumerate([m0, m1, m2, m3]):
            for _ in range(cnt):
                poly = poly_mul_linear(poly, K1[a], deg)
                deg += 1
        # Extract sum over x_members in each cyc_orb
        # Note: poly[n1,n2,n3] = sum_{x in orb(n0,n1,n2,n3)} chi_w(x)
        # So for a cyc_orb xi, K_cyc[wi, xi] = sum_{o in xi} poly[o[1], o[2], o[3]]
        # Wait: since r is constant on each cyc_orb (taking value r_xi on EVERY vector x in xi),
        # hat{r}(w) = sum_xi r_xi * (sum_{x in xi} chi_w(x)) = sum_xi K_cyc[wi, xi] * r_xi!
        for xi, x_members in enumerate(cyc_orbs):
            K_cyc[wi, xi] = sum(poly[o[1], o[2], o[3]] for o in x_members)

    return cyc_orbs, cyc_sizes, K_cyc

def solve_delsarte_lin(d):
    cyc_orbs, cyc_sizes, K_cyc = build_krawtchouk(d)
    C = len(cyc_orbs)
    bounds = []
    for ci, members in enumerate(cyc_orbs):
        n0, n1, n2, n3 = members[0]
        if n0 == d:
            bounds.append((1.0, 1.0))  # r(0) = 1
        elif (n1 == 0 and n2 == 0) or (n1 == 0 and n3 == 0) or (n2 == 0 and n3 == 0):
            # Pure-class vector (in {0,+-1}^d U {0,+-2}^d U {0,+-3}^d \ {0}): FORBIDDEN in V!
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, 1.0))
    # Maximize sum_xi cyc_sizes[xi] * r_xi  s.t.  K_cyc @ r >= 0
    res = linprog(-cyc_sizes, A_ub=-K_cyc, b_ub=np.zeros(C), bounds=bounds, method="highs")
    val = -res.fun
    k_ub = int(math.floor(math.log(val + 1e-9, 7)))
    print(f"d={d:2d} (C={C:3d}): Delsarte_lin = {val:14.4f} (^{1/d:.3f} = {val**(1/d):.6f}) | "
          f"theta^d = {theta7**d:14.4f} | ratio = {val/(theta7**d):.6f} | k_ub = {k_ub} (7^{k_ub}={7**k_ub})")

for d in range(1, 14):
    solve_delsarte_lin(d)
