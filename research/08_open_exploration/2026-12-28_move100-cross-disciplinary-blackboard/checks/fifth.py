"""A triangle with exact threshold five in the scalar moment hierarchy."""

from pathlib import Path
from fractions import Fraction
import numpy as np
from fourth import triangle, v, co, scale, small, p, P

H = ((1, -1, 2, 2, 0, 0), (0, 0, 1, -1, 2, 2), (2, 2, 0, 0, 3, -3))
reverse = tuple(
    tuple(x * (-1) ** i for i, x in enumerate(row[4:] + row[2:4] + row[:2]))
    for row in (H[1], H[0], H[2])
)
E, L = triangle(np.array(H))
assert len(L) == 1929 and not L[0].any()
B = E[(E != 0).sum(axis=1) <= 4]
I, y = [
    list(map(int, line.split()))
    for line in Path(__file__).with_suffix(".txt").read_text().splitlines()
]
n = len(B)
assert len(set(I)) == len(I) == n == 246 and min(I) >= 0 and max(I) < len(L) - 1
R = B @ L[1:][I].T % 7
unit = 10**11
Y = np.array(
    [[int(t) for t in row] for row in np.rint(np.linalg.inv(co[R]) * unit)],
    dtype=object,
)
N = np.array(v, dtype=object)[R]
den = scale * unit
a = abs(Y).sum(axis=1)
e = max(abs(Y @ N - den * np.eye(n, dtype=object)).sum(axis=1) + 2 * n * a)
z = P * Y[:, 0] - p * Y.sum(axis=1)
assert e < den and min(z - a) * (den - e) > e * max(abs(z) + a)
B = E[(E != 0).sum(axis=1) <= 5][1:]
assert len(y) == len(B) == 408
norm = sum(map(abs, y))
assert norm < 10**9
odds = round(Fraction(p * 10**9, P - p))
assert all(abs(Fraction((p + s) * 10**9, P - p - s) - odds) < 2 for s in (-1, 1))
for start in range(1, len(L), 256):
    R = B @ L[start : start + 256].T % 7
    assert (
        min(np.array(y, dtype=np.int64) @ (np.array(small, dtype=np.int64)[R] + odds))
        > 4 * norm
    )
print("Positive four-coordinate law and strict five-coordinate separator verified")
