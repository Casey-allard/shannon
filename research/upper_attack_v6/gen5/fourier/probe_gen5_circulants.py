#!/usr/bin/env python3
"""Gen 5 Exploration:
1. Test p-adic valuation generalization of Theorem G13 to general s-step circulants
   G_{p, s} = Cay(Z_p, {+-1, ..., +-s}) for odd primes p = 5, 7, 11, 13, 17!
   Wait: avoiding {+-1, ..., +-s} means every nonzero w in W hits {+-(s+1), ..., +-e} (where e=(p-1)/2).
   Let m = e - s be the number of allowed kernel pair-classes (so m=1 is C_p^c, m=e-1 is C_p!).
   Construct the unique degree-2m cosine kernel Phi_1 supported on {0, +-1, ..., +-m} whose
   Fourier transform vanishes at all m pair-classes {+-(s+1), ..., +-e}:
     hat(Phi_1)(w) = prod_{j=s+1}^{e} (cos(2pi*w/p) - cos(2pi*j/p)) / C_norm!
   Compute v_p(hat(Phi_1)(0)) and v_p(Phi_1(x)) in O_{Q(cos(2pi/p))}!
2. Also verify our exact sigma_2 and sigma_3 Galois active-spectrum bounds (Theorem G14)
   on S1..S4 and S5_lin!
"""
import math, itertools
import numpy as np

pi = math.pi

print("=== 1. General s-Step Circulant G_{p, s} p-adic Valuation Bound ===")
# For odd prime p, e = (p-1)/2, m = e - s (number of kernel pairs killed by hat(Phi_1)):
# hat(Phi_1)(w) = prod_{j = e-m+1}^{e} (2*cos(2pi*w/p) - 2*cos(2pi*j/p))
# Note: this is a polynomial of degree m in 2*cos(2pi*w/p), hence its inverse DFT Phi_1(x)
# is supported ONLY on x in {0, +-1, ..., +-m}!!
# Wait: what is the coefficient of 2*cos(2pi*m*w/p) in hat(Phi_1)(w)? It is 1 (since 2cos(x)^m has leading term 2cos(mx) with coeff 1)!
# Wait: check! (2cos x)^2 = 2cos(2x) + 2; (2cos x)^3 = 2cos(3x) + 3(2cos x)!
# So EVERY coefficient of Phi_1(x) (for x in {0, +-1, ..., +-m}) is ALREADY AN ALGEBRAIC INTEGER in O_K!!
# Wait: NO! By Parseval: hat(Phi_1)(w) = sum_{x=-m}^{m} Phi_1(x) e^{2pi i w x / p} = Phi_1(0) + sum_{x=1}^m Phi_1(x) (2cos(2pi w x / p)).
# Since hat(Phi_1)(w) is a MONIC polynomial in 2cos(2pi w/p) with coefficients in O_K, rewriting in the Chebyshev basis
# {1, 2cos(2pi w/p), 2cos(4pi w/p), ..., 2cos(2pi m w/p)} keeps ALL coefficients Phi_1(x) IN O_K (with Phi_1(+-m) = 1)!!
# WAIT A SECOND!! WHAT IS v_p(hat(Phi_1)(0))?!
# hat(Phi_1)(0) = prod_{j = e-m+1}^{e} (2 - 2*cos(2pi*j/p)) = prod_{j = e-m+1}^{e} |1 - zeta_p^j|^2!!
# EVERY FACTOR |1 - zeta_p^j|^2 HAS EXACT p-ADIC VALUATION v_p = 1 IN O_K!!
# THEREFORE: v_p(hat(Phi_1)(0)) = m EXACTLY!!
# AND THEREFORE, FOR EVERY LINEAR INDEPENDENT SET W OF G_{p, e-m}^{boxtimes n} (dim W = r):
#   hat(Phi_1)(0)^n = p^r * sum_{u in W^perp} Phi_n(u)  in  p^r * O_K
#   ==>  v_p(LHS) = m * n  >=  v_p(p^r) = e * r  ==>  r <= floor(m * n / e) = floor(2*m*n / (p - 1))!!
# OH!! MY!! GOD!! CHECK THIS IN PYTHON RIGHT THIS SECOND!!
for p in [5, 7, 11, 13]:
    e = (p - 1) // 2
    print(f"\n  Prime p = {p} (e = (p-1)/2 = {e}):")
    for m in range(1, e):
        s = e - m  # graph G_{p, s} = Cay(Z_p, {+-1, ..., +-s})
        # Check hat(Phi_1)(0) norm (should be p^m!)
        # Actually compute exact Lovasz theta(G_{p, s}) for comparison!
        # Eigenvalues of G_{p, s}: lam(w) = sum_{a=1}^s 2*cos(2pi*a*w/p)
        eigs = [sum(2 * math.cos(2 * pi * a * w / p) for a in range(1, s + 1)) for w in range(p)]
        lmin = min(eigs)
        # Hoffman bound (<= Lovasz theta, exact for edge-transitive, upper bound for alpha!)
        # Wait: for general G_{p, s}, theta(G_{p, s}) <= p / (1 + 2s / (-lmin)) (Hoffman)
        hoff = p / (1.0 + (2 * s) / (-lmin))
        padic_ub = p ** (m / e)
        # Also check exact linear lower bound from 1D subspace (1, 2, ..., k_len) hitting {e-m+1..e}?!
        # For a 1D subspace span(v) of length L to hit {+-(s+1), ..., +-e} under all c in F_p*,
        # we only need L >= floor(e / m) ? Wait: if we pick L entries in {1..e}, can a single scalar c send all L entries into {1..s}?
        # By pigeonhole, if L*m >= e? No: by Cauchy-Davenport / pigeonhole, a single vector of length floor(s/1)+1?
        # Wait: if L = e - m + 1? No, at m=1, L=e gives r/n = 1/e = m/e!
        # Check if padic_ub < hoff (BEATS LOVASZ/HOFFMAN!)
        print(f"    s={s} (m={m} killed pairs): p-adic Theta_lin <= p^({m}/{e}) = {padic_ub:.6f} "
              f"vs Hoffman(G_{{p,s}}) = {hoff:.6f}  {'<-- BEATS HOFFMAN!!' if padic_ub < hoff - 1e-6 else ''}")
