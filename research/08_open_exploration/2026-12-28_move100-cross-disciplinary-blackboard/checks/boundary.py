"""Exact cut prices and signed-cycle control for G56."""

from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def d(x):
    return min(x % 7, -x % 7)


Q = list(product(range(7), repeat=2))
D = [(a, b) for a, b in Q if d(a) <= 2 and d(a) + d(b) <= 3]


def dot(h, x):
    return sum(a * b for a, b in zip(h, x))


def active(r, s):
    return max(d(s), d(r + s), d(r - s)) <= 2


assert not any((a or b) and max(d(3 * a - b), d(3 * b - a)) <= 1 for a, b in D)
assert [
    (i, j) for i, j in product(range(-2, 3), repeat=2) if active(3 * i - j, -i + 3 * j)
] == [(-2, 1), (-2, 2), (-1, 2), (0, 0), (1, -2), (2, -2), (2, -1)]

unit = 10**9
v = [unit, 623489802, -222520934, -900968868, -900968868, -222520934, 623489802]


def poly(x):
    return 8 * x**3 + 4 * unit * x**2 - 4 * unit**2 * x - unit**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in v[1:4])
lo, hi = F(-v[3] - 2, unit), F(-v[3] + 2, unit)
T0, T1 = [7 * c / (1 + c) for c in (lo, hi)]
assert T1 < F(3318, 1000)
weights = {
    (0, 1): [110991626, 160387547, 89008374, 89008374, 71379174, 39612453, 39612453],
    (0, 2): [0, 160387547, 71379174],
    (0, 3): [110991626, 110991626, 61595706, 61595706, 0],
    (1, 0): [160387547, 71379174, 0, 110991626, 89008374, 39612453, 39612453, 89008374],
    (1, 1): [110991626, 61595706, 61595706, 110991626, 0],
    (1, 2): [21983253, 49395921, 49395921, 110991626],
    (1, 3): [89008374, 71379174, 57241653, 14137521],
    (2, 0): [200000000, 200000000, 200000000],
    (2, 1): [74293612, 74293612, 74293612],
    (2, 2): [61595706, 110991626, 110991626, 61595706],
    (2, 3): [71379174, 0, 14137521, 57241653, 89008374],
    (3, 0): [200000000, 200000000, 200000000, 0, 0, 0],
    (3, 1): [71379174, 14137521, 89008374, 57241653],
    (3, 2): [61595706, 110991626, 0, 110991626, 0, 61595706],
    (3, 3): [61595706, 110991626, 110991626, 61595706],
}
assert set(weights) == set(product(range(4), repeat=2)) - {(0, 0)}
small = {(0, 1), (1, 0), (2, 0), (3, 0)}
medium = {(0, 3), (1, 1), (2, 2), (3, 2), (3, 3)}


def price(h):
    return F(
        (
            7001
            if h in small
            else 11008 if h in medium else 15177 if h == (2, 1) else 14770
        ),
        1000,
    )


for h, y in weights.items():
    B = [x for x in D if d(dot(h, x)) <= 1 and x < tuple(-a % 7 for a in x)]
    assert len(y) == len(B) and min(y) >= 0
    diagonal = 10**8 + 100
    for z in Q:
        assert (
            diagonal * unit + sum(t * (v[dot(z, x) % 7] - 2) for t, x in zip(y, B)) > 0
        )
    assert F(49 * diagonal, diagonal + sum(y)) < price(h)
for n in range(4, 16):
    assert F(7001, 1000) * F(15177, 1000) ** (n - 1) < (49 / T1) ** n
    assert F(11008, 1000) ** 2 * F(15177, 1000) ** (n - 2) < (49 / T1) ** n
    if n <= 11:
        assert F(11008, 1000) * F(15177, 1000) ** (n - 1) < (49 / T1) ** n
    assert (
        F(11008, 1000) * F(15177, 1000) ** 10 * F(14770, 1000) ** (n - 11)
        < (49 / T1) ** n
    )
    assert (T1**5 / 343) ** n < 2 ** (1 + (n >= 5) + (n >= 9) + (n >= 14))
for degree, cap in [(2, 0), (3, 1), (4, 3)]:
    assert T1 ** (degree + 3) / 343 < 2 ** (cap + 1)
print("Signed cycle, residual cliques and all 15 end forms verified")

# On the 21 board the generators u=(0,1), v=(1,-2), u+v and
# their negatives give all six nonzero confusable differences.
C = [x for x in D if d(dot(x, (2, 1))) <= 1]
assert set(C) == {(0, 0), (0, 1), (0, 6), (1, 5), (6, 2), (1, 6), (6, 1)}
Y = [
    (a, b)
    for a, b in product(C, repeat=2)
    if tuple((s + t) % 7 for s, t in zip(a, b)) in C
]


def lift(g, h):
    u, v = g[1], g[0] - 2 * g[1]
    return any(
        max(d(dot(a, h) + u), d(dot(b, h) + v), d(dot(a, h) + dot(b, h) + u + v)) <= 1
        for a, b in Y
    )


for g, h in product(Q[1:], repeat=2):
    assert lift(g, h) or lift(h, g), (g, h)

T = F(3318, 1000)
a = T * F(15177, 49000)
b = T * F(14770, 49000)
c = T * F(11008, 49000)
g2 = T**9 / 343**2
assert 1 < b < a and c * a**7 * b**14 < 1
assert a**63 * b**120 * g2**2 < 1
print(
    "2304 directed edge choices have a lift in at least one direction. Cycle and core bounds verified"
)
