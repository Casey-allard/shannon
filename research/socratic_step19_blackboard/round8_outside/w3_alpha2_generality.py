"""Seat omega red-team of alpha-2 ("linear codes obey the Galois-averaged Lovasz bound").
alpha-2 proves, for cycles C_p:  (prod_sigma |sigma theta(C_p)|)^(1/d) = p^((p-3)/(p-1)) = G15 linear-code bound
p^(deg(complement)/(p-1)).  Test whether the identity  GM_sigma |sigma(theta(G))| = p^(deg(Gbar)/(p-1))
holds for OTHER circulants Cay(Z_p, S).  If it fails, the cycle identity is a coincidence of two formulas and the
causal reading is unsupported.  theta of a circulant is an LP:  theta = p / max{ 1 + 2 sum_s b_s : hhat(t) >= 0 }.
Conjugates: apply t -> m t to the active constraint set of the optimal vertex.  Standalone (scipy HiGHS + mpmath).
"""
import itertools, math, sys
import numpy as np
from scipy.optimize import linprog
import mpmath as mp
mp.mp.dps = 60

def theta_lp(p, Sp):
    d = (p - 1) // 2
    c = -2 * np.ones(len(Sp))
    A = np.array([[-2 * math.cos(2 * math.pi * t * s / p) for s in Sp] for t in range(1, d + 1)])
    r = linprog(c, A_ub=A, b_ub=np.ones(d), bounds=[(None, None)] * len(Sp), method="highs")
    slack = np.ones(d) - A @ r.x
    active = [t + 1 for t in range(d) if abs(slack[t]) < 1e-9]
    return p / (1 - r.fun), active, r.x

def conj_values(p, Sp, active):
    d = (p - 1) // 2
    vals = []
    for m in range(1, d + 1):
        rows = [[2 * mp.cos(2 * mp.pi * ((m * t) % p) * s / p) for s in Sp] for t in active]
        if len(active) != len(Sp):
            return None
        b = mp.lu_solve(mp.matrix(rows), mp.matrix([-1] * len(Sp)))
        vals.append(p / (1 + 2 * sum(b)))
    return vals

for p in (7, 11, 13):
    d = (p - 1) // 2
    for k in range(1, d):
        for Sp in itertools.combinations(range(1, d + 1), k):
            th, active, b = theta_lp(p, Sp)
            cv = conj_values(p, Sp, active)
            if cv is None:
                print(f"p={p} S=+-{Sp}: degenerate vertex (active={active}), skipped"); continue
            norm = mp.fprod(cv)
            pred = d - k   # G15 exponent: deg(Gbar)/(p-1) in units where v(p)=1 over degree d  ->  p^(d-k) in the norm
            from fractions import Fraction
            r = norm / mp.mpf(p) ** pred
            fr = Fraction(str(mp.nstr(r, 40))).limit_denominator(10 ** 7)
            exact = abs(mp.mpf(fr.numerator) / fr.denominator - r) < mp.mpf(10) ** (-25)
            unit_at_p = exact and fr.numerator % p != 0 and fr.denominator % p != 0
            tag = "p-part = G15" if unit_at_p else "p-part MISMATCH"
            gm = "GM = G15" if (exact and abs(fr) == 1) else "GM != G15 (extra primes %s)" % fr
            print(f"p={p} S=+-{Sp}: theta={th:.6f} Norm = p^{pred} * ({fr})  [{tag}; {gm}]")
