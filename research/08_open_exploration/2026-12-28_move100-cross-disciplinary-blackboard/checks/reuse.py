"""Verify the conditional continuation using only the five guaranteed separations."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations

if not __debug__:
    raise ValueError("Assertions required")
price = F("335.522567")


def sep(a, b):
    return any(
        "*" not in (u, v) and (int(u) - int(v)) % 5 in (2, 3)
        for u, v in zip(a, b, strict=True)
    )


rules = ["03 30", "13 21", "22", "33", "42 34"]
for i, row in enumerate(rules):
    for a, b in combinations(row.split(), 2):
        assert sep(a, b)
    for a in row.split():
        assert sep(a, "00")
        for b in rules[(i + 2) % 5].split():
            assert sep(a, b)


def join(a, b):
    prefix = sum((a[0] * b[0]) ** i for i in range(10))
    return [
        F(
            int(10**24 * prefix * sum(a[int(u)] * b[int(v)] for u, v in row.split())),
            10**24,
        )
        for row in rules
    ]


@cache
def tree(n):
    if n == 1:
        return [F(v) / price for v in (5, 5, 330, 330, 5)]
    return join(tree(n // 2), tree(n - n // 2))


def rot(a, k):
    return a[k:] + a[:k]


tails = rot(join(rot(tree(39), 3), tree(14)), 3)
sites = [tree(8), tree(28), tree(7), rot(tree(39), 2), tails]
rows = ["00", "21", "42", "13", "34", "0*", "32", "23", "20"]
menus = ["22 43", "33", "33", "22", "22", "01 14 30", "12 31", "24 43", "02 20"]
patterns = [
    row + exit_pair + "*"
    for row, menu in zip(rows, menus, strict=True)
    for exit_pair in menu.split()
]
patterns.extend(rows[i] + "00" + str(j) for j, i in enumerate([1, 7, 8, 6, 4]))
for a, b in combinations(patterns, 2):
    assert sep(a, b), (a, b)


def weight(word):
    v = F(1)
    for a, s in zip(word, sites, strict=True):
        if a != "*":
            v *= s[int(a)]
    return v


score = sum(map(weight, patterns))
assert score > 1 + F(3, 10**8)
assert F("3.25879320") ** 5 < 32 + price
print(len(patterns), "patterns, excess", float(score - 1))
