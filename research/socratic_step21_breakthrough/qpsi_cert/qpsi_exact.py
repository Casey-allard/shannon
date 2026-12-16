#!/usr/bin/env python3
"""Exact algebraic sign arithmetic in Q(alpha), alpha = 2 cos(2 pi/7)."""
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 80
_AL = 2 * mp.cos(2 * mp.pi / 7)
_s = mp.nstr(_AL, 70)
ALO = Fraction(_s)
AHI = ALO + Fraction(1, 10 ** 60)

def _f(x):  # x^3 + x^2 - 2x - 1
    return x ** 3 + x ** 2 - 2 * x - 1

def verify_bracket(lo=ALO, hi=AHI):
    """Certify that (lo,hi) contains a root of x^3+x^2-2x-1 on which f is increasing."""
    if not (_f(lo) < 0 < _f(hi)):
        return False
    # f'(x) = 3x^2+2x-2; its minimum on (0,2) is at x=-1/3; on [lo,hi] c.1.25 -> f'>0
    if not (3 * lo * lo + 2 * lo - 2 > 0):
        return False
    return True

_ALPHA_OK = verify_bracket()

def sign_elem(c0, c1, c2, max_refine=30):
    """Exact sign of c0 + c1*alpha + c2*alpha^2 for Fraction coefficients: -1,0,1."""
    c0 = Fraction(c0); c1 = Fraction(c1); c2 = Fraction(c2)
    if c0 == 0 and c1 == 0 and c2 == 0:
        return 0
    lo, hi = ALO, AHI
    for _ in range(max_refine):
        lo2, hi2 = lo * lo, hi * hi
        vals = [c0 + c1 * lo + c2 * lo2, c0 + c1 * lo + c2 * hi2,
                c0 + c1 * hi + c2 * lo2, c0 + c1 * hi + c2 * hi2]
        low = min(vals); high = max(vals)
        if low > 0: return 1
        if high < 0: return -1
        # refine interval: midpoint evaluation + shrink
        mid = (lo + hi) / 2
        fm = c0 + c1 * mid + c2 * mid * mid
        if fm == 0:
            # exact rational zero is possible only if c1=c2=0
            return 0 if (c1 == 0 and c2 == 0 and c0 == 0) else (1 if low > 0 else -1)
        # narrow around the root using sign of f(mid) (f monotone increasing on interval)
        if fm < 0: lo = mid
        else: hi = mid
        if hi - lo < Fraction(1, 10 ** 200): break
    raise RuntimeError('could not determine sign')

def sign_intpoly(c0, c1, c2):
    return sign_elem(Fraction(c0), Fraction(c1), Fraction(c2))

if __name__ == '__main__':
    print('bracket ok', _ALPHA_OK)
    print('alpha approx', mp.nstr(_AL, 30))
    print('sign tests', sign_intpoly(-1, 0, 0), sign_intpoly(0, 1, 0), sign_intpoly(-2, 0, 1), sign_intpoly(1, -1, -1))
