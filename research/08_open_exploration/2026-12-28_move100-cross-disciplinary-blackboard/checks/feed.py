"""Finite ingredients for the mixed-row counterexample."""

from fractions import Fraction
from itertools import product


def lee(x):
    return abs((x + 3) % 7 - 3)


forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]


def value(x, j):
    return (sum(a * b for a, b in zip(x, forms[j - 1])) + 3) % 7 - 3


A, B, C = (1, 2), (2, -1), (2, 1)
D = list(
    (x, y)
    for x, y in product(range(-3, 4), repeat=2)
    if abs(x) <= 2 and abs(x) + abs(y) <= 3
)


def cost(x):
    return sum(lee(value(x, j)) >= 2 for j in range(1, 6))


small = [x for x in D if cost(x) <= 2]
assert len(small) == 5 and A in small and B in small and C in D and cost(C) == 3
assert [value(C, i) for i in range(1, 6)] == [-1, 2, 0, -2, -2]
for x in small:
    for y in [z for z in small if z != (0, 0)]:
        for sign in (-1, 1):
            if lee(value(y, 3) + sign * value(x, 4)) <= 1:
                assert abs(value(x, 4)) == 1
                assert value(y, 3) == -2 * sign * value(x, 4)


def check(p, t):
    m = 4 * p + t
    assert 3 <= t <= p and not (t % 3 or p % 3)
    roots = list(range(2 * p))
    U = list(range(2 * p, 3 * p))
    V = list(range(3 * p, 4 * p))
    W = list(range(4 * p, m))
    rows = []
    for i in range(0, m, 3):
        rows.extend(
            [
                [(i, 1, 1), (i + 1, 1, 1), (i + 2, 1, -1)],
                [(i, 2, 1), (i + 1, 2, 1), (i + 2, 2, 1)],
            ]
        )
    for i in roots:
        rows.append([(i, 3, 1), ((i - 1) % (2 * p), 4, -1 if i == 0 else 1)])

    def send(src, dst):
        for i, z in enumerate(dst):
            rows.append([(z, 3, 1), (src[i], 4, 1), (src[(i + 1) % len(dst)], 5, 1)])

    for i, z in enumerate(U):
        rows.append([(z, 3, 1), (2 * i, 5, 1), (2 * i + 1, 5, 1)])
    send(U, V)
    send(V[:t], W)
    for group in [V[t:], W]:
        for i, z in enumerate(group):
            rows.append([(z, 4, 1), (group[i - 1], 5, -1)])
    assert len(rows) == 5 * m // 3 + p
    assert all(len({i for i, j, s in row}) == len(row) for row in rows)
    assert sorted((i, j) for row in rows for i, j, s in row) == list(
        product(range(m), range(1, 6))
    )
    assert all(
        lee(sum(s * value(C, j) for i, j, s in row if i in W)) <= 1 for row in rows
    )
    print(m, len(rows), "boards and outputs, tail collision checked")


for params in [(3, 3), (6, 3), (51, 48)]:
    check(*params)


for a, b in product((-1, 1), repeat=2):
    (x,) = [
        z
        for z in D
        if value(z, 4) == 2 * a and value(z, 5) == 2 * b and abs(value(z, 3)) <= 1
    ]
    assert (2 * value(x, 1), 2 * value(x, 2)) == (3 * a - b, -a - 3 * b)
probs = []
for j in range(4):
    weights = [2] * j + [1] * (3 - j)
    probs.append(
        Fraction(
            sum(
                lee(sum(a * b for a, b in zip(signs, weights))) <= 1
                for signs in product((-1, 1), repeat=3)
            ),
            8,
        )
    )
a, b, c, d = probs
assert 2**12 * a * b**3 * c**3 * d == Fraction(3, 2)
print("Triple probabilities and exponential factor verified", probs)

# G59 controls
layers = [
    [(i, i + 1) for i in range(1, 13, 2)],
    [(1, 3, 5), (2, 7, 9), (4, 8, 11), (6, 10, 12)],
    [(3, 10, 11), (1, 9, 12), (2, 5, 8), (4, 6, 7)],
]
for layer in layers:
    assert sorted(sum(layer, ())) == list(range(1, 13))
assert all(
    any(sum(u[i - 1] for i in row) % 2 for layer in layers for row in layer)
    for u in product((0, 1), repeat=12)
    if any(u)
)
signs = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1), (1, 1, 1)]
for v in (A, B):
    for e in product((-1, 0, 1), repeat=3):
        if any(e):
            assert any(
                lee(value(v, j) * sum(a * b for a, b in zip(e, s))) > 1
                for j, s in enumerate(signs, 1)
            )
print("G59 binary and single-direction obstructions checked")
