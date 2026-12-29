"""Exact lower certificates after erasing a separable continuation."""

import runpy
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

G = runpy.run_path(str(Path(__file__).with_name("reuse.py")))
sep = G["sep"]
rows = [p[:4] for p in G["patterns"][:15]] + ["2*00"]
assert all(sep(a, b) for a, b in combinations(rows, 2))
assert all(sep("3*00", p) for p in rows[:-1])


def score(sites):
    return sum(
        prod(s[int(x)] for s, x in zip(sites, w, strict=True) if x != "*") for w in rows
    )


@cache
def v(n):
    if n == 1:
        return [F(a) / F("335.52265") for a in [5, 5, 330, 330, 5]]
    return G["join"](v(n // 2), v(n - n // 2))


s = score([v(8), v(27), v(8), G["rot"](v(39), 2)])
print("physical", float(s - 1))
assert s > 1
c = F("1.102885")


def t(z):
    x = F(z) / 1024
    b = F(".109")
    assert 1 + 2 * b > (c + b * x) ** 2
    y = 1 + c * x + b * x * x
    for _ in range(10):
        y = y * y - x * x
        y = F(-(-y * 10**24 // 1), 10**24)
        x *= 2
    return [a / y for a in [x, x, 1, 1, x]]


a, b, d, e = map(t, [".11740", ".41681", ".11749", ".59581"])
s = score([a, b, d, G["rot"](e, 2)])
print("sparse", float(s - 1))
assert s > 1

# Join two copies at the fourth column with opposite distance tests.
woven = [
    p[:3] + q[:3]
    for p in rows
    for q in rows
    if (int(p[3]) - 2 * int(q[3]) - 2) % 5 == 0
]
assert all(sep(a, b) for a, b in combinations(woven, 2))


def doubled(sites):
    return sum(
        prod(s[int(x)] for s, x in zip(sites, w, strict=True) if x != "*")
        for w in woven
    )


@cache
def v2(n):
    if n == 1:
        return [F(a) / F("335.522878") for a in [5, 5, 330, 330, 5]]
    return G["join"](v2(n // 2), v2(n - n // 2))


s = doubled(list(map(v2, [8, 27, 8, 5, 30, 5])))
print("paired rows", len(woven), "physical", float(s - 1))
assert s > 1
c = F("1.102928")
s = doubled(list(map(t, [".11960", ".40509", ".11966", ".07349", ".45538", ".07373"])))
print("paired sparse", float(s - 1))
assert s > 1

# Expose the first site of the paired table to a third copy.
triple = [
    p[:3] + q[1:]
    for p in rows
    for q in woven
    if (int(p[3]) - 2 * int(q[0])) % 5 == 0
]
assert len(triple) == 135
assert all(sep(a, b) for a, b in combinations(triple, 2))


def third(sites):
    return sum(
        prod(s[int(x)] for s, x in zip(sites, w, strict=True) if x != "*")
        for w in triple
    )


@cache
def v3(n):
    if n == 1:
        return [F(a) / F("335.522973") for a in [5, 5, 330, 330, 5]]
    return G["join"](v3(n // 2), v3(n - n // 2))


s = third(list(map(v3, [2, 5, 2, 27, 7, 5, 30, 5])))
print("three tables physical", float(s - 1))
assert s > 1
c = F("1.102951")
values = ".02879 .07823 .02880 .39880 .10947 .07518 .44929 .07554"
s = third(list(map(t, values.split())))
print("three tables sparse", float(s - 1))
assert s > 1
