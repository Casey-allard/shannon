"""Exact one-letter and exponent checks for Four window."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")


def apart(x, y):
    return (x-y) % 7 in (2, 3, 4, 5)


rows = [((-1, 1), (0, 2), (3,), (4,)), ((-1,), (0,), (1, 3), (2, 4))]
for row in rows:
    for a, choices in enumerate(row):
        assert all(not apart(a, x) for x in choices)
        assert all(apart(x, y) for x, y in combinations(choices, 2))
        for b in range(4):
            if apart(a, b):
                assert all(apart(x, y) for x, y in product(choices, row[b]))
for j in range(4):
    assert sum(len(row[j]) for row in rows) == 3

for t in (1, 2, 3):
    for mask in range(1, 64):
        reachable = {(i + z*t) % 7 for i in range(6) if mask >> i & 1 for z in (-1, 0, 1)}
        assert 6*len(reachable) >= 7*mask.bit_count()

L100 = F(12, 7)**100 * F(4, 7)
assert F(10, 9)**100 * 54**10 < L100
assert 4**25 / L100 < F(4, 7)
assert F(6, 7)**5 < F(4, 7)
# c/2 <= 1/8, which lies below the binary counterexample threshold.
assert F(6, 5)**2 > F(7, 5)
print("Both expansion maps, 189 Hall checks and exact exponent comparisons passed.")
