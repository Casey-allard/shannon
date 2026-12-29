"""One surviving letter, or two on the vertical line. Exact separators."""

from itertools import product
from pathlib import Path
from overlaps import cosines, unit


def d(x):
    return min(x % 7, -x % 7)


F = range(7)
J = (-1, 0, 1)
X = set(product(F, repeat=2))
D = {(i, j) for i, j in X if d(i) <= 2 and d(i) + d(j) <= 3}
assert all(
    any((a * t % 7, b * t % 7) in D for t in range(1, 7)) for a, b in X - {(0, 0)}
)
for v in X - D:
    W = {tuple((x + y * z) % 7 for x, z in zip(a, v)) for a in D for y in J}
    assert any(all(w[i] in (3, 4) for w in X - W) for i in [0, 1])
print(len(X - D), "one-output slab inclusions")


def half(x):
    return x <= tuple(-i % 7 for i in x)


O = [x for x in product(F, repeat=3) if half(x)]
rows = Path(__file__).with_suffix(".txt").read_text().splitlines()
assert len(rows) == 6
for (b, c), row in zip(product((1, 2, 3), (2, 3)), rows):
    W = {
        (i, (j - b * t) % 7, (k - c * t) % 7)
        for i, j in D
        for k, t in product(J, repeat=2)
    }
    E = [x for x in O[1:] if x in W]
    Z = [
        (i, j, k)
        for i, j, k in O
        if (i, j, k) == (0, 0, 0)
        or max(map(d, (j, i + j, i - j, k, b * j + c * k))) > 2
    ]
    coefficients = list(map(int, row.split()))
    assert len(coefficients) == len(E)

    def lower(z):
        return sum(
            a * cosines[sum(i * j for i, j in zip(x, z)) % 7] - 2 * abs(a)
            for x, a in zip(E, coefficients)
        )

    assert min(map(lower, Z)) > 900 * unit
    print(b, c, len(E), len(Z), "separator above 900")
