#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 2 / Probe 1 -- TOTAL PSD-critical catalysis via linear codes (Chord B4 decider).

Setting: n = a + b coordinates over Z_7; X = PSD-critical coords (kernel w_{u1}), Y = Motzkin-Straus coords (w_1).
Let C <= F_7^n be a linear code with every nonzero codeword having a +-3 coordinate (C avoids S_0\\{0},
S_0={0,+-1,+-2}^n) and H = C^perp.  p_H = uniform on H lies in the min-face of w_{u1}^{(x)n}:
    p_H^T w_{u1}^{(x)n} p_H = 7^{-n} sum_{c in C} lambda(c) = theta^{-n}            (Stage 18 P_+ / Iso VII).
Direct space: p_H^T (w_{u1}^{(x)a} (x) w_1^{(x)b}) p_H = |H|^{-1} sum_{h in H cap {0,+-1}^n} u1^{wt(h_X)}.
=> If NO h in H cap {0,+-1}^n has h_Y != 0 ("Y is free"), then mu_{a,b} = theta^{-(a+b)} EXACTLY,
   i.e. the b MS coordinates are TOTALLY catalysed to theta (kappa = theta).
Search random/structured codes for the largest free fraction |Y|/n.  Exact verification in Fourier space too.
< 60 s CPU.
"""
import os, sys, time, itertools
import numpy as np
T0 = time.time()
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
TBUDGET = float(sys.argv[2]) if len(sys.argv) > 2 else 50.0
u1 = 1 / (2 * np.cos(np.pi / 7)); TH = 7 / (1 + 2 * u1)
lam_u1 = np.array([1 + 2 * u1 * np.cos(2 * np.pi * k / 7) for k in range(7)])
lam_1 = np.array([1 + 2 * np.cos(2 * np.pi * k / 7) for k in range(7)])


def span(G):
    k, n = G.shape
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    return (coeffs @ G) % 7


def avoids_S0(C):
    nz = C[np.any(C != 0, axis=1)]
    return bool(np.all(np.any((nz == 3) | (nz == 4), axis=1)))


SMALL = {}
def small_vecs(n):
    if n not in SMALL:
        SMALL[n] = np.array(list(itertools.product([0, 1, 6], repeat=n)), dtype=np.int64)
    return SMALL[n]


def free_coords(G):
    """h in H iff G h = 0 mod 7.  Return boolean mask of coordinates j with h_j = 0 for all small h in H."""
    n = G.shape[1]; S = small_vecs(n)
    inH = np.all((S @ G.T) % 7 == 0, axis=1)
    Hs = S[inH]
    return ~np.any(Hs != 0, axis=0), Hs


def mixed_value_fourier(C, Ymask):
    n = C.shape[1]
    tot = 0.0
    for c in C:
        v = 1.0
        for i in range(n):
            v *= lam_1[c[i]] if Ymask[i] else lam_u1[c[i]]
        tot += v
    return tot / 7 ** n


best = {}
tried = 0
for n in range(3, 11):
    for k in range(1, n):
        if 7 ** k > 3000: continue
        tries = 0
        while tries < 400 and time.time() - T0 < TBUDGET * (n - 2) / 8:
            tries += 1; tried += 1
            G = rng.integers(0, 7, size=(k, n))
            if np.linalg.matrix_rank(G) < k: continue
            C = span(G)
            if len(np.unique(C, axis=0)) < 7 ** k or not avoids_S0(C): continue
            free, Hs = free_coords(G)
            nf = int(free.sum())
            key = (n,)
            if nf > 0 and (key not in best or nf / n > best[key][0]):
                val = mixed_value_fourier(C, free)
                best[key] = (nf / n, nf, k, G.copy(), val)
print(f"tried {tried} random codes, t={time.time()-T0:.1f}s")
for (n,), (fr, nf, k, G, val) in sorted(best.items()):
    a, b = n - nf, nf
    print(f"  n={n}: [n,{k}]_7 code, FREE MS coords b={nf} (fraction {fr:.3f}); mixed value*theta^n = {val*TH**n:.12f}"
          f"  => 1/mu_({a},{b}) = theta^{n} = {TH**n:.6f}  (kappa-per-MS-coord = theta)   G={G.tolist()}")
if not best:
    print("  no code with a free coordinate found")
