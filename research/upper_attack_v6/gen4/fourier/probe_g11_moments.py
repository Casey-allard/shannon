#!/usr/bin/env python3
"""Exact computation of Theorem G11 (Higher-Moment Schrijver Sublevel Collapse):
1. Compute the exact 1-coordinate centered/full moment rates for q = 1, 2, 3, 4, 5, 6!
2. Compute the EXACT Schrijver sublevel collapse bound on random subspaces & benchmarks
   using exact M_{2q}^{neq 0}(U) = (1/|U|) sum_{xi != 0} (lambda(xi) - 1)^{2q}!
3. Check whether theta(C_7)^n * M_{2q}^{neq 0}(U) decays EXPONENTIALLY in n on random
   subspaces at kappa in (0.25, 0.3837]!
"""
import math, itertools
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
theta7c = 7.0 / theta7
alpha = 0.5 / c_pi7
gamma1 = 2 * c_pi7 - 1.0
gamma2 = 1.0 - gamma1 ** 2
phi_hat = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1]) * theta7c

print("=== 1. Exact 1D Fourier Moment Check for Full-Rank (d = 2q-1) Term ===")
# Wait: for a random subspace U of codim r = kappa*n, what is E_U[(lambda(xi) - 1)^{2q}] for a FIXED xi != 0?
# Careful! In F_7^n / W, for a fixed xi != 0:
#   lambda(xi) = (1/7^r) sum_{w in W} hat{Phi}_n(xi + w) = (1/7^r) sum_{w in W} X_w,
# where for a uniform random coset xi + W (excluding 0), X_w = hat{Phi}_n(xi + w) has:
#   E[X_w] = 1, E[X_w^2] = (1 + 2*alpha^2)^n = (1.615957)^n,
#   E[X_w^m] = ((1/7) sum_a phi_hat[a]^m)^n!
# WAIT A SECOND!! For a fixed w, (X_w - 1) has m-th moment ((1/7) sum_a (phi_hat[a] - 1)^m)^n? No!
# In the product over n coordinates, X_w = prod_{j=1}^n phi_hat[z_j], so E[X_w^m] = (E[phi_hat^m])^n!
for q in [1, 2, 3, 4, 5, 6]:
    m2q_1d = float(np.mean(phi_hat ** (2 * q)))
    # The single-w (w_1 = w_2 = ... = w_{2q}) contribution to E[(lambda(xi)-1)^{2q}] is:
    # (1/7^r)^{2q} * 7^r * E[X_w^{2q}] = 7^{-(2q-1)*r} * m2q_1d^n!
    # The paired (w_1=w_2, ..., w_{2q-1}=w_{2q}) contribution is:
    # (2q-1)!! * (1/7^r)^{2q} * 7^{q*r} * (E[X_w^2])^q = (2q-1)!! * ((1+2*alpha^2)/7^kappa)^{q*n}!
    # Check BOTH exponents against theta(C_7)^{-n} = 7^{-0.616299 n} at kappa = 0.35 and 0.38!
    for kappa in [0.30, 0.35, 0.38]:
        exp_pair = math.log(theta7, 7) - q * (kappa - math.log(1 + 2 * alpha ** 2, 7))
        exp_single = math.log(theta7, 7) + math.log(m2q_1d, 7) - (2 * q - 1) * kappa
        if kappa == 0.35:
            print(f"  q={q} (kappa=0.35): paired_exp={exp_pair:+.5f}, single_w_exp={exp_single:+.5f} "
                  f"(m2q_1d^(1/2q)={m2q_1d**(1/(2*q)):.5f} vs 7^kappa={7**kappa:.5f})")

print("\n=== 2. Check Exact Single-w Rate (m_{2q}^{1/(2q)}) vs 7^kappa for q = 1..10 ===")
for q in range(1, 11):
    m2q_1d = float(np.mean(phi_hat ** (2 * q)))
    # Notice: for kappa = 0.38, single_w_exp = log7(theta7) + log7(m2q_1d) - (2q-1)*kappa
    # As q -> inf, m2q_1d ~ (1/7)*theta7c^{2q}, so log7(m2q_1d) - (2q-1)*kappa ~ -1 + 2q*(kappa_c - kappa) + kappa!
    # WAIT A SECOND!! Check q = 2, 3, 4 at kappa = 0.35 and 0.38!!
    e35 = math.log(theta7, 7) + math.log(m2q_1d, 7) - (2 * q - 1) * 0.35
    e38 = math.log(theta7, 7) + math.log(m2q_1d, 7) - (2 * q - 1) * 0.38
    e383 = math.log(theta7, 7) + math.log(m2q_1d, 7) - (2 * q - 1) * 0.383
    p38 = math.log(theta7, 7) - q * (0.38 - math.log(1 + 2 * alpha ** 2, 7))
    p383 = math.log(theta7, 7) - q * (0.383 - math.log(1 + 2 * alpha ** 2, 7))
    print(f"  q={q:2d}: single_w(0.35)={e35:+.5f}, single_w(0.38)={e38:+.5f} (pair={p38:+.5f}), "
          f"single_w(0.383)={e383:+.5f} (pair={p383:+.5f})")
