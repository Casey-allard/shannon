"""Finite witness and outward bounds on every fixed-orientation binary tree."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations

if not __debug__:
    raise ValueError("Assertions required")

patterns = ["000", "210", "420", "131", "341", "0*3", "322", "234", "203"]
for u, v in combinations(patterns, 2):
    assert any(
        "*" not in (a, b) and (int(a) - int(b)) % 5 in (2, 3)
        for a, b in zip(u, v, strict=True)
    )


def down(x):
    return F(int(x * 10**24), 10**24)


r = F("335.521234")


@cache
def pair(n, price=r):
    if n == 1:
        return 330 / price, 5 / price
    h, z = pair(n // 2, price)
    v, w = pair(n - n // 2, price)
    prefix = sum((z * w) ** i for i in range(10))
    return down(h * v * prefix), down((h * w + z * v) * prefix)


def weight(pattern):
    out = F(1)
    for a, n in zip(pattern, (14, 28, 39), strict=True):
        if a != "*":
            out *= pair(n)[a not in "23"]
    return out


score = sum(map(weight, patterns))
assert score > 1 + F(16, 10**8)
assert F("3.2587908") ** 5 < 32 + r
print("PASS nine patterns, excess", float(score - 1), file=sys.stderr)

# Break the orientation restriction inside the third tree.
target = F("335.521452")


def group(n):
    h, z = pair(n, target)
    return z, z, h, h, z


def rotate(u):
    return u[2:] + u[:2]


left = group(4)
right = rotate(group(39))
terms = [("03", "30"), ("13", "21"), ("22",), ("33",), ("42", "34")]
multiplier = sum((left[0] * right[0]) ** i for i in range(10))
last = rotate(
    [multiplier * sum(left[int(a)] * right[int(b)] for a, b in row) for row in terms]
)
score2 = sum(
    group(10)[int(a)] * (1 if b == "*" else group(28)[int(b)]) * last[int(c)]
    for a, b, c in patterns
)
assert score2 > 1 + F(15, 10**8)
assert F("3.25879122") ** 5 < 32 + target
print("PASS internal rotations, excess", float(score2 - 1), file=sys.stderr)

# Lower bounds for inverse background weights. Above 115 use a linear minorant.
R = F("335.521235")
y = [None, R / 330]
for n in range(2, 230):
    y.append(
        down(min(y[i] * y[n - i] - F(i * (n - i), 4356) for i in range(1, n // 2 + 1)))
    )
assert min(y[1:]) > 1
slope = y[115] / 115
assert all(y[i] >= i * slope for i in range(115, 230))
assert all((y[j] - 1) / j >= F(1, 115) + 1 / (4356 * slope) for j in range(1, 116))
assert slope * slope - F(1, 4356) >= 2 * slope / 115
print("PASS tail induction", file=sys.stderr)


def ceil(x):
    return -(-x.numerator // x.denominator)


scale = 10**11
for i in range(1, 116):
    print(ceil(scale / y[i]), ceil(scale * i / (66 * y[i])))
