"""Rational margins for TERMINAL.md, plus finite checks of the change of law."""
from fractions import Fraction as F
from itertools import product
from math import cos, log, pi

if not __debug__:
    raise RuntimeError("Run without -O")


def ln(x, upper):
    # Bound log x by range reduction then 2 atanh.
    assert x > 0
    if x < 1:
        return -ln(1/x, not upper)
    if x > 2:
        return ln(F(2), upper) + ln(x/2, upper)
    z = (x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1, 21, 2)) + (
        2*z**21/(21*(1-z*z)) if upper else 0)


def h(x, upper):
    return -x*ln(x, not upper)-(1-x)*ln(1-x, not upper)


def constants():
    a, b = F(".9009688679"), F(".9009688680")
    def cubic(x):
        return 8*x**3-4*x**2-4*x+1
    assert cubic(a) < 0 < cubic(b)
    l, r = 1/(2*b), 1/(2*a)
    p, q = (1+2*l)/7, (1+2*r)/7
    assert 0 < p < q < F(1, 2) < l < r < 1
    assert 2*r*(1-r) > F(".49")
    assert l-r*(1-l)*q > 0 and r+r*(1-l)*(r-p) < 1
    ln2 = ln(F(2), True)
    assert 2*ln2/4000000+F(1, 2**30) < F(".49")/10**6
    cost = -ln(1-q, False)
    d = r*ln(r/p, True)+(1-r)*ln((1-r)/(1-p), True)
    assert (d/(l-q)+cost/p)*r/p < 4
    tol = F(1, 2**30)
    gap = ln(1/(3*q), False)-tol-F(".004")-ln2/1024
    assert 0 < gap < cost and q/l*(1-gap/cost) < F(".41")
    assert 4*F(".000001")/p**2 < F(".0001")
    assert 2*r*F(".000001")/p**3 < F(".007")**2
    for w in [F(0), F(".41")]:
        lower = (1-r*w)*ln(1/q-1, False)+w*h(r, False)-tol
        upper = ln2+h(F(".0001"), True)+(r*(1/p-1)*w+F(".007"))*ln(F(3, 2), True)
        assert lower-upper > F(".018")
    assert ln(1/q, False)-h(F(1, 4), True)-ln(F(6), True)/4 > tol
    print("PASS terminal: rational dyadic, divergence, frequency, entropy margins")


def replay(code, m):
    """Evaluate (1) and (2) for every nonempty terminal subset."""
    u = 1/(2*cos(pi/7))
    p = (1+2*u)/7
    n = len(code[0])
    masks = list(product((0, 1), repeat=m))
    def joint(x, z, v):
        mass = 1/len(code)
        for a, b, t in zip(x, z, v):
            w = t if a in (1, 6) else 0
            mass *= w if b else 1-w
        return mass
    def kl(a, b):
        return sum(w*log(w/b[t]) for t, w in a.items() if w)
    mu = {z: p**sum(z)*(1-p)**(m-sum(z)) for z in masks}
    law = {(x, z): joint(x, z, [u]*m) for x in code for z in masks}
    out = {z: sum(law[x, z] for x in code) for z in masks}
    gap = -n*log(p)-log(len(code))-kl(out, mu)
    assert gap > 0
    for subset in masks[1:]:
        new = {}
        tc, moment = 0., 0.
        def outside(z):
            return tuple(a for a, b in zip(z, subset) if not b)
        for s in set(map(outside, masks)):
            rows = [z for z in masks if outside(z) == s]
            mass = sum(out[z] for z in rows)
            if not mass:
                continue
            v = [u]*m
            ref = {z: mass for z in rows}
            for i, test in enumerate(subset):
                if not test:
                    continue
                r = sum(law[x, z] for x in code if x[i] in (1, 6) for z in rows)/mass
                v[i] += u*(1-u)*(u*r-p)
                moment += mass*r*(u*r-p)**2
                for z in rows:
                    ref[z] *= u*r if z[i] else 1-u*r
            tc += kl({z: out[z] for z in rows}, ref)
            for x in code:
                for z in rows:
                    new[x, z] = joint(x, z, v)
        assert abs(sum(new.values())-1) < 1e-11
        obs = {z: sum(new.get((x, z), 0) for x in code) for z in masks}
        assert kl(obs, mu)-kl(out, mu) <= gap+2*kl(new, law)+1e-11
        assert .49*moment <= gap+tc+1e-11


if __name__ == "__main__":
    constants()
    base = [tuple(map(int, s)) for s in "12 14 26 31 33 45 51 53 65".split()]
    replay(base, 2)
    square = [a+b for a in base for b in base]
    for m in range(1, 5):
        replay(square, m)
    print("PASS terminal: path square and products, all prefix widths and final subsets")

def random_pivots():
    low, high = F(".9009688679"), F(".9009688680")
    l, r = 1/(2*high), 1/(2*low)
    p = (1+2*r)/7
    assert -ln(p, True)-h(p, True)+2*h(r, False)/7 > F(".783")
    def mix(x):
        return (x+l)*ln(x+l, False)-x*ln(x, True)-l*ln(l, True)
    assert (mix(F(1))+mix(F(1, 2)))/7 > F(".249")
    # exp(.699)+4exp(-4.98)<exp(.713), equivalently
    # exp(5.679)(exp(.014)-1)>4.
    import math
    assert sum(F("5.679")**j/math.factorial(j) for j in range(22))*F(".014") > 4
    assert h(F("1e-5"), True)+F("1e-5")*ln(F(28), True)+F(".001") < F(".003")
    weights = {0: 9, 2: 10, 4: 9}
    for a in (0, 2, 4):
        val = 0
        for pivot in range(7):
            def prob(b, u):
                return F(1) if b == pivot else u if (b-pivot) % 7 in (1, 6) else F(0)
            lo, hi = prob(a, l), prob(a, r)
            x, y = [sum(weights[b]*prob(b, u) for b in weights) for u in (l, r)]
            if lo:
                val += hi*ln(y/(weights[a]*lo), True)
            if hi < 1:
                val += (1-lo)*ln((28-x)/(weights[a]*(1-hi)), True)
        assert val/7 < F(".699")
    print("PASS random pivots: triple posterior and list margins")


if __name__ == '__main__':
    random_pivots()
