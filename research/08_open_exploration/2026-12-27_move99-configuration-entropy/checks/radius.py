"""Directed bounds for the covering-radius equivalence and finite block checks."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

from terminal import h, ln

if not __debug__:
    raise RuntimeError("Run without -O")

root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').exists())
sys.path.insert(0, str(root/"scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d


def entropy(q, r, up):
    return h(r, up)+r*ln(F(q-2, 2), up)


def bracket(q, lo, hi, left, right):
    assert entropy(q, F(left), True) < lo < hi < entropy(q, F(right), False)


def constants():
    q, r = F(".9009688679"), F(".9009688680")
    def cubic(x):
        return 8*x**3-4*x*x-4*x+1
    assert cubic(q) < 0 < cubic(r)
    bracket(7, ln((1+1/r)/2, False), ln((1+1/q)/2, True),
            ".007926205", ".007926207")
    lower = F("3.2588407547461085")
    bracket(7, ln(7/(2*lower), False), ln(7/(2*lower), True),
            ".011141347", ".011141349")
    target = entropy(7, F(".008"), False)
    assert target-ln((1+1/q)/2, True) > F(".00042")
    assert target > ln(7/(2*F("3.316262")), True)
    assert entropy(7, F(".008"), True) < ln(7/(2*F("3.316261")), False)
    z = F(1, 310)
    p = 5*z/(2+5*z)
    assert p == F(1, 125)
    s = F(".011141349")
    assert s*ln(s/p, True)+(1-s)*ln((1-s)/(1-p), True) < F(".000554")
    bracket(5, ln(F(5, 4), False)/2, ln(F(5, 4), True)/2,
            ".021271446", ".021271448")
    print("PASS C7 and C5 radius brackets and conditional rate at 1/125")


def replay(B, q):
    n = len(B[0])
    assert all(any((i-j) % q not in {0, 1, q-1} for i, j in zip(x, y))
               for x, y in combinations(B, 2))
    targets = list(product(range(q), repeat=n))
    tiles = [{tuple((a+b) % q for a, b in zip(x, offset))
              for offset in product(range(2), repeat=n)} for x in B]
    assert len(set.union(*tiles)) == len(B)*2**n
    radii = []
    for t in targets:
        ds = [sum((a-b) % q not in (0, 1) for a, b in zip(t, x)) for x in B]
        assert ds == [min(sum(a != b for a, b in zip(t, z)) for z in U) for U in tiles]
        radii.append(min(ds))
    # A fixed adjacent-list query and one with nonadjacent lists.
    for lists in [[(0, 1)]*n, [(i % q, (i+2) % q) for i in range(n)]]:
        freq = [0]*(n+1)
        for shift in targets:
            for x in B:
                freq[sum((a+b) % q not in pair for a, b, pair in zip(x, shift, lists))] += 1
        assert freq == [len(B)*comb(n, i)*2**(n-i)*(q-2)**i for i in range(n+1)]
    z = F(1, 310)
    b = (2+(q-2)*z)/q
    p = (q-2)*z/(q*b)
    W = [F(0)]*(n+1)
    for query in targets:
        weights = [F(1, len(B))]*len(B)
        ratio = 1
        for pos, pivot in enumerate(query):
            hit = [(x[pos]-pivot) % q in (0, q-1) for x in B]
            a = sum(w for w, ok in zip(weights, hit) if ok)
            factor = a+(1-a)*z
            weights = [w*(1 if ok else z)/factor for w, ok in zip(weights, hit)]
            ratio *= factor/b
        row = [sum((i-j) % q not in (0, 1) for i, j in zip(query, x)) for x in B]
        assert ratio == sum(z**j for j in row)/(len(B)*b**n)
        for j in row:
            W[j] += z**j/(len(B)*(q*b)**n)
    assert W == [comb(n, j)*p**j*(1-p)**(n-j) for j in range(n+1)]
    print("PASS packing, from queries to sequential losses,  radii, arbitrary lists and translated branching", q, n, len(B),
          "radius", max(radii))


if __name__ == "__main__":
    constants()
    replay([(i, 2*i % 5) for i in range(5)], 5)
    replay(c5_nonlinear_keyed_flat_4d(), 5)
    replay([(0,), (2,), (4,)], 7)
    replay([(0, 0), (0, 3), (1, 5), (2, 0), (2, 2),
            (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)], 7)
