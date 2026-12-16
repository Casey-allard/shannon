"""Seat alpha verification 1: the places of theta(C_n).
Standalone.  Checks, in exact arithmetic (sympy) plus floats:
 (a) conjugates of theta(C_p), p prime: norm = +-p^{d-1}, d=(p-1)/2;
     geometric mean of |conjugates| = p^{(p-3)/(p-1)} = the linear-code bound of Thm G15;
 (b) number of positive conjugates (Galois silence) versus balance (GM == theta);
 (c) C_9 (prime power): norm, sign pattern;
 (d) the Lovasz kernel 1 + a(X + X^-1), a = 1/(2cos(pi/n)), has a = -1/2 mod the prime above p,
     i.e. reduces to -(2X)^-1 (X-1)^2: checked through Norm(1+2a) divisible by p and exactly +-p.
"""
import math
import sympy as sp

def conj_thetas(n):
    ks = [k for k in range(1, n, 2) if math.gcd(k, 2 * n) == 1]
    return [n * math.cos(k * math.pi / n) / (1 + math.cos(k * math.pi / n)) for k in ks], ks

def exact_norm_theta(n):
    x = sp.symbols('x')
    c = sp.cos(sp.pi / n)
    th = n * c / (1 + c)
    mp = sp.minimal_polynomial(th, x)
    P = sp.Poly(mp, x)
    deg = P.degree()
    norm = (-1) ** deg * P.all_coeffs()[-1] / P.all_coeffs()[0]
    return sp.nsimplify(norm), deg, mp

ok = True
for n in (5, 7, 11, 13):
    vals, ks = conj_thetas(n)
    d = (n - 1) // 2
    norm, deg, mp = exact_norm_theta(n)
    assert deg == d
    gm = abs(float(norm)) ** (1.0 / d)
    g15 = n ** ((n - 3) / (n - 1))
    npos = sum(1 for v in vals if v > 0)
    print(f"C_{n}: theta={vals[0]:.10f} conj={[round(v, 6) for v in vals]} norm={norm} "
          f"GM={gm:.6f} G15={g15:.6f} positive_conjugates={npos} balanced={abs(gm - vals[0]) < 1e-9}")
    ok &= abs(abs(norm) - n ** (d - 1)) == 0 and abs(gm - g15) < 1e-9
    prod = 1.0
    for v in vals: prod *= v
    ok &= abs(prod - float(norm)) < 1e-6 * abs(float(norm))
# C_9
vals, ks = conj_thetas(9)
norm, deg, mp = exact_norm_theta(9)
print(f"C_9: theta={vals[0]:.10f} conj={[round(v, 6) for v in vals]} (k={ks}) norm={norm} deg={deg} "
      f"GM={abs(float(norm)) ** (1 / deg):.6f} positive_conjugates={sum(1 for v in vals if v > 0)}")
ok &= (norm == 243)
# (d) Norm(1+2a) = n^d / Norm(theta)
x = sp.symbols('x')
for n in (5, 7, 9, 11, 13):
    a = 1 / (2 * sp.cos(sp.pi / n))
    P = sp.Poly(sp.minimal_polynomial(1 + 2 * a, x), x)
    nm = (-1) ** P.degree() * P.all_coeffs()[-1] / P.all_coeffs()[0]
    p = 3 if n == 9 else n
    print(f"n={n}: Norm(1+2a) = {nm}  (so 1+2a lies in the prime above {p}; a = -1/2 there)")
    ok &= (abs(nm) == p)
print("ALL CHECKS PASS" if ok else "CHECK FAILED")
assert ok
