"""Exact checks of branch collision lower bounds and the G203 reslicing."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, log, prod
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions required")


def check_tree(q, inner):
    # Two stages of two positions, the second pair order depends on the first choice.
    B = len(inner)
    D = Fraction(q, 2)
    words = []
    for j, (a, b) in enumerate(inner):
        for x, y in inner:
            c, d = (x, y) if j % 2 else (y, x)
            words.append((a, b, (c+j) % q, (d+2*j) % q))
    assert all(any((x-y) % q not in (0, 1, q-1) for x, y in zip(u, v))
               for u, v in combinations(words, 2))
    for k in range(5):
        worst = 0
        for S in combinations(range(4), k):
            counts = Counter(tuple((w[i]+z) % q for i, z in zip(S, bits))
                             for w in words for bits in product(range(2), repeat=k))
            collision = Fraction(q**k * sum(c*c for c in counts.values()),
                                 (B**2 * 2**k)**2)
            # Independent pair-overlap expansion of the second moment.
            pairs = sum(prod({0: 2, 1: 1, q-1: 1}.get((u[i]-v[i]) % q, 0)
                             for i in S) for u in words for v in words)
            assert pairs == sum(c*c for c in counts.values())
            worst = max(worst, collision)
        pressure = 0
        for i in range(3):
            b = min(2*i, k)
            for j in range(i, 3):
                h = 2*(j-i)
                z_moment = sum(comb(k-b, z)*comb(4-2*i-k+b, h-z)*D**z
                               for z in range(h+1)) / comb(4-2*i, h)
                pressure = max(pressure, D**b*z_moment/B**(i+j))
        assert (4+1)*worst >= pressure
        if k in (0, 4):
            assert worst == pressure
    print("q, B, full collision", q, B, worst)


check_tree(5, [(j, 2*j % 5) for j in range(5)])
check_tree(7, [(0,0), (0,2), (1,4), (2,6), (2,1),
               (3,3), (4,5), (4,0), (5,2), (6,4)])
root = Path(__file__).resolve().parents[4]
words = json.loads((root/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']


def factor(S):
    counts = Counter(tuple(w[i] for i in S) for w in words)
    return Fraction(367**367, prod(c**c for c in counts.values()))


def split(i):
    return factor(range(i+1))*factor(range(i, 5))/(factor([i])*factor(range(5)))


charges = [split(i) for i in (3, 1, 2)]
assert min(charges) > 1
terms = [(log(x.numerator)-log(x.denominator))/367 for x in charges]
print("G203 consecutive I2 I3 I5 and mean per frame", *terms, sum(terms)/5)
