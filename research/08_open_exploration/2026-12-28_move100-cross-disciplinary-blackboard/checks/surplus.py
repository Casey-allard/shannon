"""Finite ingredients for the signed-cycle clique proof. Pure integer checks."""

from fractions import Fraction as F
from itertools import product


def lee(x):
    return abs((x + 3) % 7 - 3)


forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]
pairs = {}
for a, b in product(range(-3, 4), repeat=2):
    if abs(a) > 2 or abs(a) + abs(b) > 3 or (a, b) <= (0, 0):
        continue
    w = tuple(lee(a * r + b * s) for r, s in forms)
    if sum(j > 1 for j in w) == 2:
        pairs[a, b] = w
assert pairs == {(1, 2): (1, 2, 2, 1, 0), (2, -1): (2, 1, 2, 0, 1)}
print("Two choices up to negation", pairs)

# Enclose the tree recursion with outward rounding. The map is increasing on [0,1].
scale = 10**22
lo = hi = scale
for _ in range(2000):
    den = 199 * scale
    lo = 100 * lo * (2 * scale - lo) // den
    hi = (100 * hi * (2 * scale - hi) + den - 1) // den
    assert 0 < lo <= hi <= scale
x, y = F(lo, scale), F(hi, scale)
s = F(100, 199) * (x * (2 - x)) ** 2
upper = F(100, 199) * (y * (2 - y)) ** 2
f = y * y * (3 - 2 * y)
n = 2 * (F(13, 100) - F(1, 32))
excess = n * (3 * s / 2 - f) - 2 * upper**2
assert excess > F(1, 10**8)
print("Guaranteed excess fraction above", float(excess))

# Compare all pairs of binary inputs at one retained hard vertex.
for d in (2, 3):
    assignments = list(product((-1, 1), repeat=d))
    for v in product((-3, -2, 2, 3), repeat=d):

        def signature(bits):
            return tuple(b * (1 if t > 0 else -1) for b, t in zip(bits, v))

        for b in assignments:
            signs = signature(b)
            if abs(sum(signs)) != d - 2:
                continue
            assert (
                sum(signs[i] != signs[j] for i in range(d) for j in range(i)) == d - 1
            )
            for c in assignments:
                if sum(signature(c)) == sum(signs):
                    assert lee(sum(t * ((i - j) // 2) for t, i, j in zip(v, b, c))) <= 1
assert 3**2 * 2 > 4**2
print("All degree-two and degree-three comparisons passed")
