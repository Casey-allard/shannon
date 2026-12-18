"""Seat omega, round 8.  Idea W1: interlacing-count ("Cramer count") bound.

For a real symmetric M with unit diagonal and M_xy = 0 on non-adjacent x != y, every independent
set S has M|_S = I, so by Cauchy interlacing |S| <= #{eigenvalues of M that are >= 1}.
For M^{(x)n} the count is a large-deviation count; its exponential rate per letter is
    rate(M) = exp( max { H(P) : sum_t P_t log|mu_t| >= 0, P supported on mu_t != 0 } )
(sign parity only costs a factor <= 1).  We scan the circulant family M = I + beta*A on C_5, C_7, C_9
and report the minimum rate.  Purpose: decide whether this non-rank, non-PSD spectral count escapes
the 3.5 (rank) and theta (PSD) seals.  Standalone; no repo imports.
"""
import math
import numpy as np
from scipy.optimize import brentq

def rate(mu, mult):
    mu = np.asarray(mu, float); mult = np.asarray(mult, float)
    keep = np.abs(mu) > 1e-12
    l = np.log(np.abs(mu[keep])); m = mult[keep]
    # maximise H(P) s.t. E_P[l] >= 0 ; P_t ~ m_t exp(s l_t), s >= 0
    def stats(s):
        lw = np.log(m) + s * (l - l.max())
        lw = lw - lw.max()
        w = np.exp(lw); Z = w.sum(); p = w / Z
        lp = lw - math.log(Z)                      # log p, finite even when p underflows
        return float((p * l).sum()), float(-(p * (lp - np.log(m))).sum())
    e0, h0 = stats(0.0)
    if e0 >= 0:
        return math.exp(h0)
    if l.max() < 0:
        return 0.0
    s = brentq(lambda s: stats(s)[0], 0.0, 5000.0)
    return math.exp(stats(s)[1])

def cyc(n):
    ts = range(0, n // 2 + 1)
    c = np.array([math.cos(2 * math.pi * t / n) for t in ts])
    mult = np.array([1.0] + [2.0] * (n // 2))
    return c, mult

for n in (5, 7, 9):
    c, mult = cyc(n)
    theta = n * math.cos(math.pi / n) / (1 + math.cos(math.pi / n))
    best = (1e9, None)
    for beta in np.linspace(-3, 3, 60001):
        mu = 1 + 2 * beta * c
        r = rate(mu, mult)
        if r < best[0]:
            best = (r, beta)
    print(f"C_{n}: theta={theta:.6f}  n/2={n/2}  min_beta rate={best[0]:.6f} at beta={best[1]:.5f}")
