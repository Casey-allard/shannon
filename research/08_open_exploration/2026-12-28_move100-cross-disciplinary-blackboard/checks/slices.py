"""Exact checks for the 3D and 4D spectral viewer."""

from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")

F = range(7)
z = (6,) * 4
A, B = [[x for x in product((0, 2), repeat=4) if sum(x) % 4 == r] + [z] for r in (2, 0)]


def delete(C, i):
    return Counter(x[:i] + x[i + 1 :] for x in C)


def conflicts(C):
    return [
        (x, y)
        for x, y in combinations(C, 2)
        if all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))
    ]


def power(C, k):
    # Coefficients of the seventh roots in the squared Fourier magnitude.
    v = [sum(i * j for i, j in zip(k, x)) % 7 for x in C]
    return Counter((x - y) % 7 for x in v for y in v)


assert all(delete(A, i) == delete(B, i) for i in range(4))
assert conflicts(A) == [] and conflicts(B) == [((0,) * 4, z)]
assert Counter(((x[0] + x[3]) % 7, x[1], x[2]) for x in A) != Counter(
    ((x[0] + x[3]) % 7, x[1], x[2]) for x in B
)

active = changed = both = 0
for k in product(F, repeat=4):
    positive = all(j not in (3, 4) for j in k)
    # Both coefficient sums are 81, so equality at a primitive seventh
    # root is equivalent to equality of all seven integers.
    different = power(A, k) != power(B, k)
    assert different == all(k)
    active += positive
    changed += different
    both += positive and different
    if positive:
        assert not k[0] or any(k[1] == j * k[0] % 7 for j in F)
        if all(k):
            assert any(k[1] == j * k[0] % 7 for j in F[1:])
assert (active, changed, both) == (625, 1296, 256)
print("343 modes agree at k4=0, 216 differ per nonzero slice, 256 active differences")

# G55. Check the four-output cover costs using rational lower bounds.
from fractions import Fraction

for r in range(1, 5):
    assert Fraction(7 ** (r - 1), (2**r + 6) // 7) < Fraction(3317, 1000) ** r


def gap(x):
    return min(x % 7, -x % 7)


def in_A(x, y):
    r, s = 3 * x + 3 * y, x - y
    return max(gap(s), gap(r + s), gap(r - s)) <= 2


for x, y in product(F, repeat=2):
    if in_A(x, y):
        assert bool(x) == bool(y) and (gap(x) == 1) == (gap(y) == 1)
print("Four-output clique costs and two consecutive multiplier constraints verified")
