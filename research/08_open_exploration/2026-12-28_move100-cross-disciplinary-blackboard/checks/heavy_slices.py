"""Check constants exactly and finite orthogonality/box formulas directly."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import pi
import cmath


def cubic(x):
    return 1 - x - 2*x**2 + x**3


lo, hi = F(5549581, 10**7), F(5549582, 10**7)
assert cubic(lo) > 0 > cubic(hi)
T = 7 / (1 + 2*lo)
q, bound, D = F("2.854"), F("2.92"), F("3.5")
assert T**3 < 49
assert T * F("6.02") / 7 < q
assert F("3.25") * (F("6.02")/7)**2 > 1
assert q**9 * D < bound**10
assert T**11 < 14 * bound**10
assert (T / 7 * D / 7) == T/14
p = F(32, 125)
assert T**125 * hi**32 < F("2.8535")**125
assert T**125 * (2*hi/p)**32 / (1-p)**93 < F("6.02")**125

omega = cmath.exp(2j*pi/7)
def power(words, k):
    return abs(sum(omega**(sum(x*y for x, y in zip(word, k)) % 7)
                   for word in words))**2 / len(words)


def check(words):
    n = len(words[0])
    for t in range(n+1):
        mult = Counter(x[:t] for x in words)
        spectral = sum(power(words, k+(0,)*(n-t))
                       for k in product(range(7), repeat=t)) / 7**t
        assert abs(spectral - sum(m*m for m in mult.values())/len(words)) < 1e-9


tree = list(product((0, 2, 4), repeat=3))
sample = [(i, (i+2*j)%7, j) for i in range(7) for j in (1, 3)]
for subset in (tree, tree[::3], sample, sorted(set(tree+sample))):
    check(subset)
for t in range(4):
    counts = []
    for y in product(range(7), repeat=3-t):
        prefixes = [x[:t] for x in tree
                    if all((a-b)%7 in (0,1) for a,b in zip(x[t:], y))]
        assert all(any((a-b)%7 in (2,3,4,5) for a,b in zip(x,z))
                   for x,z in combinations(prefixes, 2))
        counts.append(len(prefixes))
    assert sum(counts) == len(tree)*2**(3-t)
for k in product(range(7),repeat=3):
    tagged = [x+(0,) for x in tree]+[x+(2,) for x in sample]
    avg = sum(power(tagged, k+(a,)) for a in range(7))/7
    assert abs(avg - (len(tree)*power(tree,k)+len(sample)*power(sample,k))/len(tagged)) < 1e-9
print("Exact bounds, prefix Parseval, suffix cliques and unequal tags OK")
