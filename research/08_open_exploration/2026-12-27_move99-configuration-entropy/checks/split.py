"""SPLIT rational margins. G22 four-word numerical replay and projection tests."""
from fractions import Fraction as F
from itertools import combinations, product
from math import log, sqrt
from flags import u, T, s, close
from terminal import h, ln

if not __debug__:
    raise RuntimeError("Run without -O")


def bounds():
    a, b = F(".9009688679"), F(".9009688680")
    def cubic(x):
        return 8*x**3-4*x**2-4*x+1
    assert cubic(a) < 0 < cubic(b)
    l, r = 1/(2*b), 1/(2*a)
    sl, sh = 7/(1+2*r)-1, 7/(1+2*l)-1
    assert sl > 2 and r > l > F(1, 2)
    path = (3-r)*ln(sl, False)+h(r, False)-(3+sh*r/2)*ln(F(2), True)
    exterior = (3-l)*ln((3-l)/sl, True)+r*ln(2*r, True)
    assert path > F(".21709") and exterior < F(".18870")
    assert F(".51")*exterior < F(".09749")
    assert F("1.15")*F(".18870") < F(".21709")
    p, q = F(".191"), F(".200")
    m = 1-2*p-q
    assert m > p+q > p > 0
    for xi in (0, 1):
        x = (1-l)*xi/(sl*l)
        y = 2*(1/l-1-xi*(1/(2*r*r)-1))/sl
        assert y > 0
        cost = -ln(m, False)+x*ln(m/p, True)+y*ln(m/(p+q), True)
        excess = max(S*(cost-ln(sl, False)) for S in (sl, sh))
        excess += xi*(ln(F(2), True)-h(r, False)/r)
        assert excess < (1+sl)*F(".0545")
    assert 3*F(".0545")*F("1.32") < F(".21709")
    print("PASS split: rational exterior and path margins", float(exterior), float(path))


def entropy(joint, keys):
    p = {}
    for x, mass in joint.items():
        k = tuple(x[i] for i in keys)
        p[k] = p.get(k, 0)+mass
    return -sum(a*log(a) for a in p.values() if a)


def fresh():
    code = [(1, 0, 2), (2, 1, 4), (2, 3, 2), (2, 5, 4)]
    for x, y in combinations(code, 2):
        assert any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))
    w = [1., u, 0., 0.]
    # X, first bit, edge, fresh bit. The second bit is always silent.
    law = {}
    for x, f, edge, other in product(range(4), range(2), range(2), range(2)):
        z = 1. if x == 0 else u if f else u*(1-u)
        law[x, f, edge, other] = ((w[x] if f else 1-w[x])/4
                                  *(z if edge else 1-z)*(w[x] if other else 1-w[x]))
    close(sum(law.values()), 1)
    def H(*keys):
        return entropy(law, keys)
    K = H(0, 1)+H(0, 2)-H(0)-H(0, 1, 2)
    def slack(bit):
        val = sum(p*(2-x[bit])*log(s) for x, p in law.items())
        return val+H(bit, 2)-H(0, 2)+(2*K if bit == 1 else 0)
    G, Gf = slack(1), slack(3)
    close(G-Gf, 2*K+H(1, 2)-H(3, 2))
    defect = 0
    for edge in (0, 1):
        weights = [sum(p for k, p in law.items() if k[0] == x and k[2] == edge)
                   for x in range(4)]
        prob = sum(weights)
        mass = sum(sum(sqrt(p/prob)*(r if f else 1-r) for p, r in zip(weights, w))**2
                   /s**(2-f) for f in (0, 1))
        defect -= prob*log(mass)
    print("G22 K, G, Gfresh, projection loss", K, G, Gf, defect)
    assert K > 0 and 0 < defect < G < Gf


def certify_sign():
    # Data are rational polynomials in u. Compare joint entropy at u0
    # to its true value by coupling the two report bits and one edge.
    u0 = F(".554958132")
    poly = lambda x: x**3-2*x*x-x+1
    assert poly(u0) > 0 > poly(u0+F(1, 10**9))
    w = [F(1), u0, F(0), F(0)]
    law = {}
    for x, f, edge, other in product(range(4), range(2), range(2), range(2)):
        z = F(1) if x == 0 else u0 if f else u0*(1-u0)
        law[x, f, edge, other] = ((w[x] if f else 1-w[x])/4
                                  *(z if edge else 1-z)*(w[x] if other else 1-w[x]))
    assert sum(law.values()) == 1
    tv = F(3, 10**9)
    err = h(tv, True)+tv*ln(F(32), True)

    def H(keys, upper):
        p = {}
        for x, mass in law.items():
            k = tuple(x[i] for i in keys)
            p[k] = p.get(k, 0)+mass
        at_center = -sum(a*ln(a, not upper) for a in p.values() if a)
        return at_center+(err if upper else -err)

    def cost(high):
        return (H([0, 1], high)+H([0, 2], high)
                -H([0], not high)-H([0, 1, 2], not high))
    assert cost(False) > F(".01237")
    assert 2*cost(True)+H([1, 2], True)-H([3, 2], False) < -F(".02335")
    print("PASS G22: rational sign of fresh-report correction")


def thinning():
    close(2/(1+u), s*u)
    for a, b in enumerate([0, 0, u/(1+u), 1, 1, u/(1+u), 0]):
        w = 1 if a == 0 else u if a in (1, 6) else 0
        gram = lambda i: 1 if i == a else u if (a-i) % 7 in (1, 6) else 0
        close(b, (gram(3)+gram(4))/(1+u))
        assert b*w == 0 and b+w <= 1
    # Invert independent thinning on every delta function on a 3-bit cube.
    bits = list(product((0, 1), repeat=3))
    from math import prod
    for target, silent in product(bits, repeat=2):
        mean = 0
        for marked in bits:
            prob = prod((u*a if b else 1-u*a) for a, b in zip(silent, marked))
            mean += prob*prod(m/u if t else 1-m/u for t, m in zip(target, marked))
        close(mean, int(target == silent))
    print("PASS thinning: all seven letters and inverse on three-bit indicators")


if __name__ == "__main__":
    bounds()
    fresh()
    certify_sign()
    thinning()
