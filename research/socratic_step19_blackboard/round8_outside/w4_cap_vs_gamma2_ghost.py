"""Seat omega: check alpha's one-coordinate cap  mu_S(xi_i = +-3) <= 0.4808  against Seat Gamma's exact ghost
(round7_galois Theorem Gamma-2(i)) on C7 x C7, which has Delsarte value theta^2.  Standalone, mpmath 40 digits.
mu(xi) = p(xi)/49 is the spectral probability measure (sum_xi p = 49 f(0) = 49).
Also reports the fibre statistics f(2e_i), f(3e_i) and the code polytope conv{(0,0),(1/2,0),(0,1/2),(2/3,1/3)}.
"""
import mpmath as mp
mp.mp.dps = 40
q = 1 / (2 * mp.cos(mp.pi / 7)); th = 7 / (1 + 2 * q)
def cls(t):
    t %= 7
    return min(t, 7 - t)
def p(x, y):
    a, b = cls(x), cls(y)
    if (a, b) == (0, 0): return th ** 2
    s = {a, b}
    if 3 not in s: return mp.mpf(0)
    if s == {0, 3}: return th ** 2 * (2 * q - 1)
    if s == {1, 3}: return th ** 2 * (q * q - q + mp.mpf(1) / 2)
    if s == {2, 3}: return th ** 2 * (q - mp.mpf(1) / 2)
    return th ** 2 * q * q * (1 - q)          # (3,3)
tot = sum(p(x, y) for x in range(7) for y in range(7))
def f(d1, d2):
    return sum(p(x, y) * mp.cos(2 * mp.pi * (d1 * x + d2 * y) / 7) for x in range(7) for y in range(7)) / 49
print("sum p =", mp.nstr(tot, 15), " f(0) =", mp.nstr(f(0, 0), 15), " value p(0) =", mp.nstr(p(0, 0), 15), " theta^2 =", mp.nstr(th ** 2, 15))
print("edge values f(1,0), f(1,1), f(0,1), f(1,-1):", [mp.nstr(f(*d), 5) for d in ((1, 0), (1, 1), (0, 1), (1, 6))])
marg = sum(p(x, y) for x in (3, 4) for y in range(7)) / 49
f2, f3 = f(2, 0), f(3, 0)
print("ghost marginal mu(xi_1 = +-3) =", mp.nstr(marg, 10), "  (cap for codes 0.4808; product ghost 0.5260)")
print("f(2e_1) =", mp.nstr(f2, 10), " f(3e_1) =", mp.nstr(f3, 10))
print("identity 2/7 + 0.3563 f(2e) - 0.1272 f(3e) =", mp.nstr(mp.mpf(2) / 7 + (4 / mp.mpf(7)) * mp.cos(12 * mp.pi / 7) * f2 + (4 / mp.mpf(7)) * mp.cos(18 * mp.pi / 7) * f3, 10))
c2 = (4 / mp.mpf(7)) * mp.cos(12 * mp.pi / 7); c3 = (4 / mp.mpf(7)) * mp.cos(18 * mp.pi / 7)
print("code cap = 2/7 + (2*c2 + c3)/3 =", mp.nstr(mp.mpf(2) / 7 + (2 * c2 + c3) / 3, 10))
print("(f2,f3) inside code fibre polytope conv{(0,0),(1/2,0),(0,1/2),(2/3,1/3)}:", bool(f3 > -1e-30 and f2 <= mp.mpf(1) / 2 and f3 < 1e-30))
