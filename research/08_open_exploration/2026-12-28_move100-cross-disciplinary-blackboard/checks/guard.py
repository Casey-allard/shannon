"""G60 certificates using r=2cos(2 pi/7), r^3+r^2-2r-1=0."""

from itertools import product
from fractions import Fraction as F
from overlaps import unit, cosines


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def mul(a, b):
    v = [0] * 5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i + j] += x * y
    for i in (4, 3):
        v[i - 1] -= v[i]
        v[i - 2] += 2 * v[i]
        v[i - 3] += v[i]
    return tuple(v[:3])


def times(n, a):
    return tuple(n * x for x in a)


def lower(a):
    l, h = [F(2 * (cosines[1] + i), unit) for i in (-2, 2)]
    return sum(x * (l if x >= 0 else h) ** j for j, x in enumerate(a))


one = (1, 0, 0)
r1, r2, r3 = (0, 1, 0), (-2, 0, 1), (1, -1, -1)
R = [times(2, one), r1, r2, r3, r3, r2, r1]
X = set(product(range(7), repeat=2))


def d(x):
    return min(x % 7, -x % 7)


D = {(a, b) for a, b in X if d(a) <= 2 and d(a) + d(b) <= 3}


def soft(u, v):
    return {(a, b) for a, b in D if d(u * a + v * b) <= 1}


for u, v in X - {(0, 0)}:
    S = soft(u, v)
    if all((0, i) in S for i in range(7)):
        continue
    if u == 0 and d(v) == 2:
        assert {(1, 0), (2, 0)} <= S
    else:
        assert any(
            (a * e - b * c) % 7 and ((a + c) % 7, (b + e) % 7) in S
            for (a, b), (c, e) in product(S, repeat=2)
        )

minimum = add(times(2, r2), r3)
assert all(
    lower(add(R[a], R[b], R[(a + b) % 7], times(-1, minimum))) >= 0 for a, b in X
)
assert lower(add(times(6000, one), times(2228, minimum))) > 0

v = add(times(-1, one), r2, times(-1, r3))
Y = {
    (0, 1): v,
    (1, -2): add(times(-4, one), times(3, r2), times(-3, r3)),
    (2, 0): times(-1, r2),
    (2, 1): add(one, times(-2, v)),
}
assert all((a % 7, b % 7) in soft(3, 1) for a, b in Y)
for a, b in X:
    val = add(one, *(mul(y, R[(a * x + b * z) % 7]) for (x, z), y in Y.items()))
    assert lower(val) >= 0
    if a == b == 0:
        assert mul(val, add(times(2, one), times(-1, r3))) == times(-7, r3)
print("Solo forms, triangular minimum and all 49 guard frequencies checked")
