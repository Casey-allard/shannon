"""Exact upper rounding for three-word rows transported by a translation."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil


def add(x, v, k=1):
    return tuple((a + k * b) % 7 for a, b in zip(x, v))


def polynomial(q):
    return 8*q**3 - 4*q**2 - 4*q + 1


if not __debug__:
    raise RuntimeError("Assertions required")

lo, hi = Q("0.90096"), Q("0.90098")
assert polynomial(lo) < 0 < polynomial(hi)
scale = 100000
u = Q(55497, scale)
assert 2 * lo * u > 1
H = set(product((0, 1, 6), repeat=3))
points = set(product(range(7), repeat=3))
origin = (0, 0, 0)
scores = [None, scale**2, 55497 * scale, 55497**2]
tested = 0
for v in combinations_with_replacement(range(4), 3):
    if any(add(origin, v, k) in H for k in (2, 3, 4, 5)):
        continue
    if v == (0, 0, 1):
        continue
    banned = {add(h, v, k) for h in H for k in (0, 2, 3, 4, 5)}
    banned.update(add(origin, v, k) for k in (-1, 1))  # repeated output
    weight = {}
    for x in (points - banned) | {origin}:
        weight[x] = sum(
            scores[sum(a != 0 for a in y)]
            for k in (-1, 1)
            for y in [add(x, v, k)]
            if y in H
        )
    best = max(
        weight[x] + weight[y] + weight[z]
        for x, y in combinations(points - banned, 2)
        for z in [add(x, y, -1)]
        if z not in banned
    )
    loss = 3 - Q(3 * weight[origin] + 2 * best, 2 * scale**2)
    print(v, loss)
    assert loss > Q("0.225")
    tested += 1
assert tested == 12
for n, rows in ((160, 4), (161, 2)):
    limit = n*(1+hi)*(1-n*(1+hi)/(343*hi))
    assert rows * 7 * Q("0.225") > limit
    print(n, "wave deficit cap", float(limit), "forces", ceil(Q(n*367,49)))
