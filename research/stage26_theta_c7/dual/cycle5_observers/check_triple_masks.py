"""Verify the sign charts, mixed-corner example, and prefix aggregate at small powers."""

from collections import Counter
from fractions import Fraction
from itertools import product


def distance(a, b):
    return min((a - b) % 7, (b - a) % 7)


counts = Counter()
for x, y, z in product((-1, 0, 1), repeat=3):
    bits = [distance(a, b) == 2 for a, b in ((x, y), (y, z), (z, x))]
    assert not all(bits)
    assert (bits[0] ^ bits[1] ^ bits[2]) == (len({x, y, z}) == 3)
    counts[sum(bits)] += 1
assert counts == {0: 15, 1: 6, 2: 6}

def separates(x, y):
    return any(distance(a, b) >= 2 for a, b in zip(x, y, strict=True))

for x in product((-1, 1), repeat=2):
    y = tuple(-a for a in x)
    visible = list(product((-1, 0, 1), repeat=2))
    mixed = {z for z in visible if separates(x, z) and separates(y, z)}
    assert mixed == {(x[0], y[1]), (y[0], x[1])}
    assert sum(separates(x, z) and separates(y, z) for z in product(range(7), repeat=2)) == 32

example = [*product((-1, 1), repeat=2), (3, 3)]
assert all(separates(x, y) for i, x in enumerate(example) for y in example[i + 1:])

M, dilution, special = Fraction(56, 17), Fraction(238, 243), Fraction(27, 17)
for n in range(1, 20):
    single = multi = 0
    for r in range(n):
        term = dilution * special * 3**(n-1-r) * M**r
        single += term
        multi += term * (Fraction(9, 7)**r - 1)
    assert single <= n * (multi + 3**n)
print('Verified 27 sign triples, all oriented opposite corners, the five-word example, and 19 prefix aggregates.')
