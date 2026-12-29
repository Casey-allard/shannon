"""First dependent output block preserving ordinary theta."""

from itertools import product, permutations
import numpy as np
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % 7


bad = (1, 1, 1, 2, 3)
assert max(Counter(dot(bad, x) for x in product(range(2), repeat=5)).values()) == 6
assert 7**4 * 1000**5 < 6 * 3317**5
h = (1, 1, 2, 2, 3)


def active(z):
    return all(x % 7 not in (3, 4) for x in z)


def shift(z, i):
    return tuple(x + i * y for x, y in zip(z, h))


def orbit(x):
    a, b, c, d, e = x
    return [
        (s * u, s * v, s * w, s * z, s * e)
        for s in (-1, 1)
        for u, v in ((a, b), (b, a))
        for w, z in ((c, d), (d, c))
    ]


E = sorted(
    {min(orbit(x)) for x in product((-1, 0, 1), repeat=5) if any(x) and not dot(x, h)}
)
Z = [
    tuple(map(int, k))
    for k in "00000 00163 01140 01146 02063 02164 02253 03000 03026 03052".split()
]
assert len(E) == 9
for z in Z:
    for x in orbit(z):
        assert [i for i in range(7) if active(shift(x, i))] == ([] if any(z) else [0])

unit = 10**9
v = [unit, 623489802, -222520934, -900968868, -900968868, -222520934, 623489802]


def poly(x):
    return 8 * x**3 + 4 * unit * x**2 - 4 * unit**2 * x - unit**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in v[1:4])
M = [[8 * unit] * 10] + [[sum(v[dot(e, x)] for x in orbit(z)) for z in Z] for e in E]
M = np.array(M, dtype=object)
scale = 10**9
Y = np.array(
    [
        [int(x) for x in row]
        for row in np.rint(np.linalg.inv(M.astype(float) / (8 * unit)) * scale)
    ],
    dtype=object,
)
den = 8 * unit * scale
err = max(
    abs(Y @ M - den * np.eye(10, dtype=object)).sum(axis=1) + 160 * abs(Y).sum(axis=1)
)
assert err < den and min(Y[:, 0]) * (den - err) > err * max(abs(Y[:, 0]))
print("Weight-five output relation preserves theta exactly for multiplicities 2,2,1")
