"""Exact posterior identity, radius thresholds and the fixed-order construction."""
from fractions import Fraction as F
from itertools import combinations, product

from radius import c5_nonlinear_keyed_flat_4d, entropy, ln

if not __debug__:
    raise RuntimeError("Run without -O")


def constants():
    z = F(1, 313)
    b = (2+5*z)/7
    p, c = 5*z/(7*b), z/((1-z)*b)
    # Discrepancy implied by the existing theta bound, before any gain.
    assert entropy(7, p+c*F(".00020447"), True) < ln((1+1/F(".9009688680"))/2, False)
    assert entropy(7, p+c*F(".00020449"), False) > ln((1+1/F(".9009688679"))/2, True)
    assert p == F(5, 631) < F(".007926205")
    assert F(".007926207") < p+c*F(".000205") < F(".008")
    assert entropy(7, p+c*F(".000205"), False) > ln((1+1/F(".9009688679"))/2, True)
    z = F(1, 310)
    b = (2+5*z)/7
    assert b == F(125, 434)
    # G33 review. A short list of changes cannot hide all hit subsets.
    d, r, tau = F(".002"), F(".027"), F(1, 40)
    penalty = d*ln(1/z, True)
    assert (1-r)*ln(1/b, False) > ln(F("3.318"), True)+penalty
    assert ((1-r)*ln(1-tau+tau*b, False) +
            r*ln(1-tau+tau*b/z, False)) > penalty+F(".0025")
    assert ln(b, False)-ln(z, True)/4 > F(".17")
    lo = ln(F(310), False)-ln(F(2), True)/2
    hi = ln(F(310), True)-ln(F(2), False)/2
    assert -ln(F("3.318")*b, True) > F(".008")*hi > 0
    assert -ln(3*b, False) < F(".028")*lo
    assert ln(b, True)+F(".028")*ln(F(310), True) < 0
    assert 3*ln(F("3.318"), True) < 10
    assert z/(b-F(1, 100)) < F(1, 80)
    for shift in range(5):
        pair = [(i+shift) % 5 + 2 for i in (0, 2)]
        assert abs(pair[0]-pair[1]) in (2, 3)
    print("PASS rational noise, capacity threshold and order margins")


def order():
    # Exact ideal sum in (1) before rounding and suffix replacement.
    n = 100
    B, z = F(125, 434)-F(1, n), F(1, 310)
    v = z/B
    m = [t//50 for t in range(n+1)]
    coeff = [B**t/z**m[t] for t in range(n+1)]
    size = coeff.copy()
    size[0] /= 1-v
    total = []
    for k in range(n+1):
        mass = sum(size[t]*z**(m[t]-m[max(t-k, 0)]+max(k-t, 0)) for t in range(n+1))
        assert mass/B**k == sum(coeff[:n+1-k])+v/(1-v)
        total.append(mass)
    assert all(y <= B*x for x, y in zip(total, total[1:]))
    print("PASS ideal sums for both sides of the switch at every prefix")


def replay(code, q, scale, adjacent, uniform):
    n = len(code[0])
    assert all(any((i-j) % q not in (0, 1, q-1) for i, j in zip(x, y))
               for x, y in combinations(code, 2))
    alphabet = ([(i, (i+1) % q) for i in range(q)] if adjacent
                else list(combinations(range(q), 2)))
    z = F(1, scale)
    b = (2+(q-2)*z)/q
    p, c = (q-2)*z/(q*b), z/((1-z)*b)
    miss = energy = 0
    for query in product(alphabet, repeat=n):
        counts = [sum(x not in l for x, l in zip(word, query)) for word in code]
        weights = [(1 if uniform else i+1)*scale**(n-j) for i, j in enumerate(counts)]
        mass = sum(weights)
        miss += F(sum(w*j for w, j in zip(weights, counts)), mass)
        for i, pair in enumerate(query):
            good = sum(w for x, w in zip(code, weights) if x[i] in pair)
            other = (mass-good)*scale
            a = F(good, good+other)
            t = (z+(1-z)*a)/b
            energy += (t-1)**2/t
    size = n*len(alphabet)**n
    assert energy > 0 and miss == size*p+c*energy
    print("PASS posterior identity", q, n, len(alphabet), scale, uniform)


if __name__ == "__main__":
    constants()
    order()
    B = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2),
         (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    replay(B, 7, 310, True, True)
    replay(B, 7, 313, False, False)
    replay([(i, 2*i % 5) for i in range(5)], 5, 69, False, True)
    replay(c5_nonlinear_keyed_flat_4d(), 5, 69, True, True)
