"""Exact equality of the four-port residual theta test. Run on Wick."""

from pathlib import Path
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
F = range(7)


def d(x):
    return min(x % 7, -x % 7)


H = np.array([(2, 1), (2, 2), (2, 4), (1, 1)])
D = np.array(
    [(a, b) for a, b in product(F, repeat=2) if d(a) <= 2 and d(a) + d(b) <= 3]
)
idx = 7 ** np.arange(3, -1, -1)
O = np.array(list(product(F, repeat=4)))
E = O[O @ idx <= (-O % 7) @ idx]
cube = np.array(list(product((-1, 0, 1), repeat=4)))
W = np.zeros(2401, int)
np.add.at(W, (((D @ H.T)[:, None, :] + cube) % 7) @ idx, 1)
assert W[0] == 1
R = E[W[E @ idx] > 0]
V = E[(np.abs((E + 3) % 7 - 3) <= 2).all(axis=1)][1:]
a, b = (V @ H).T
B = V[(np.abs((np.array([b, a + b, a - b]) + 3) % 7 - 3) <= 2).all(axis=0)]
allowed = np.ones(2401, bool)
allowed[B @ idx] = False
Z = E[allowed[E @ idx]]
I = list(map(int, Path(__file__).with_suffix(".txt").read_text().split()))
n = len(R)
assert (
    len(Z) == 1097
    and len(B) == 104
    and n == len(set(I)) == len(I) == 684
    and min(I) == 0
    and max(I) < len(Z)
)
A = R @ Z[I].T % 7
unit = 10**11
Y = np.array(
    [
        [int(x) for x in row]
        for row in np.rint(np.linalg.inv(np.cos(A * 2 * np.pi / 7)) * unit)
    ],
    dtype=object,
)
scale = 10**14
v = [
    scale,
    62348980185873,
    -22252093395631,
    -90096886790241,
    -90096886790241,
    -22252093395631,
    62348980185873,
]


def poly(x):
    return 8 * x**3 + 4 * scale * x**2 - 4 * scale**2 * x - scale**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in v[1:4])
den = unit * scale
e = max(
    abs(Y @ np.array(v, dtype=object)[A] - den * np.eye(n, dtype=object)).sum(axis=1)
    + 2 * n * abs(Y).sum(axis=1)
)
col = Y[:, 0]
assert e < den and min(col) * (den - e) > e * max(abs(col))
print(
    "684 positive weights certify the four-port residual graph attains its theta ceiling"
)
