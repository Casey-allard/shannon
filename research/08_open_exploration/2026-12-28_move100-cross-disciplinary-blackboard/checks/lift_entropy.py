"""Exact finite ingredients in the random lift bound."""

from fractions import Fraction as F
from itertools import product
from math import lcm, prod


def d(x):
    return min(x % 7, -x % 7)


def weight(i, v):
    if d(v) <= 1:
        return 0
    if d(v) == 3 or i >= 4:
        return 1000
    return 1731 if i == 3 else 1269


forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]
for a, b in product(range(7), repeat=2):
    if (a or b) and d(a) <= 2 and d(a) + d(b) <= 3:
        assert (
            sum(weight(i, a * r + b * s) for i, (r, s) in enumerate(forms, 1)) >= 3000
        )
for row in ("111", "222", "34", "355", "345", "45"):
    for v in product(range(7), repeat=len(row)):
        if sum(weight(int(i), x) for i, x in zip(row, v)) <= 3000:
            continue
        assert len(v) == 3 and all(d(x) >= 2 for x in v)
        # Negation covers the second possible window.
        B = [
            b
            for b in product(range(2), repeat=3)
            if sum(x * y for x, y in zip(b, v)) % 7 in (0, 1)
        ]
        assert len(B) <= 3
        if len(B) == 3:
            assert (
                len(
                    {
                        tuple(col) if sum(col) == 1 else tuple(1 - x for x in col)
                        for col in zip(*B)
                    }
                )
                == 3
            )
            assert all(1 <= sum(col) <= 2 for col in zip(*B))
print("All board weights and exceptional row windows checked")


# Signs of rational linear combinations of logarithms by exponentiation.
def positive(terms):
    D = lcm(*(c.denominator for c, x in terms))
    ratios = [(F(x) if c > 0 else 1 / F(x), int(abs(c) * D)) for c, x in terms]
    assert prod(x.numerator**e for x, e in ratios) > prod(
        x.denominator**e for x, e in ratios
    )


def h(c, x):
    return [(-c * x, x), (-c * (1 - x), 1 - x)]


assert 3**731 > 2**1154
a, b = F(423, 1000), F(2, 3)


def slope(p):
    return [(a - 1, (1 - p) / p), (-b, (1 + p) / (1 - p)), (1, 2)]


p, q = F(59, 100), F(3, 5)
positive([(-c, x) for c, x in slope(p)])
positive(slope(q))
positive(
    h(a - 1, p)
    + h(2 * b, (1 - p) / 2)
    + [(p - 1, 2)]
    + [(c * (q - p), x) for c, x in slope(p)]
)
print("Entropy minimum and derivative signs checked exactly")
