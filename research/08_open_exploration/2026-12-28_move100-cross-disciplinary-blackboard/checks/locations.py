"""Small exact checks of G142, G143 and All Seven."""

from fractions import Fraction as F
from itertools import product


def close(x, y):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


def star(n):
    tips = set(product((1, 6), repeat=n))
    exterior = {x for x in product((0, 2, 4), repeat=n) if 4 in x}
    code = tips | exterior
    a = dict.fromkeys(tips, 1)
    a[(0,) * n] = -1
    b = dict.fromkeys(code, 1)

    def energy(left, right):
        return sum(
            i * j for x, i in left.items() for y, j in right.items() if close(x, y)
        )

    assert energy(a, a) == 1 - 2**n
    assert energy(a, b) == 0
    assert energy(b, b) == len(code)
    assert sum(a.values()) == 2**n - 1


def log_lower(x):
    assert x >= 1
    z = (x - 1) / (x + 1)
    return 2 * sum(z**i / i for i in range(1, 81, 2))


def log_upper(x):
    z = (x - 1) / (x + 1)
    return log_lower(x) + 2 * z**81 / (81 * (1 - z * z))


def entropy():
    # The three distinct roots are 2cos(2 pi j/7), j=1,2,3 in decreasing order.
    def poly(x):
        return x**3 + x * x - 2 * x - 1

    intervals = [(F(k, 10**6), F(k + 1, 10**6)) for k in (1246979, -445042, -1801938)]
    assert all(poly(a) * poly(b) < 0 for a, b in intervals)
    u, v = (-1 / x for x in intervals[2])
    assert u < v
    t = 7 / (1 + 2 * u)
    h = 0
    for a, b in [(2, 2)] + intervals[:2] * 2:
        lo = (1 + min(a * u, a * v)) / 7
        hi = (1 + max(b * u, b * v)) / 7
        h += lo * log_lower(1 / hi)
    assert h - log_upper(t) > F(328, 1000)
    # h(x)+x log(2u) = x log(2u/x)+(1-x)log(1/(1-x)).
    x = F(12, 125)
    assert x * log_upper(2 * v / x) + (1 - x) * log_upper(1 / (1 - x)) < F(327, 1000)
    assert t**125 * v**12 < F(3136, 1000) ** 125


for j in range(7):
    common = {i for i in range(7) if close((0,), (i,)) and close((i,), (j,))}
    assert len(common) == (3, 2, 1, 0, 0, 1, 2)[j]
    assert (len(common) + 1) // 2 == (2, 1, 1, 0, 0, 1, 1)[j]
    if len(common) == 2:
        assert close(*[(i,) for i in common])
for n in (1, 2, 3):
    star(n)
for size in (5, 7):
    step = size // 2
    for omitted in range(size):
        labels = [(omitted + i) % size for i in range(1, size)]
        for block in (labels[:step], labels[step:]):
            assert all(
                (i - j) % size not in (step, size - step) for i in block for j in block
            )
    assert 1 + (size - 1) * F(1, size - 1) == 2
entropy()
print("PASS intersections, star coefficients, frequency covers and entropy bounds")
