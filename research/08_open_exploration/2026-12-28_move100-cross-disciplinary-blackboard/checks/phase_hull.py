"""Support function certificate for full phase trees, including 73/33."""

from fractions import Fraction as Q
from math import comb

if not __debug__:
    raise RuntimeError("Assertions required")

t = Q("3.2584")
a, b = 7 / t**2, 12 / t**3
left, right = (t**3 - 12) / 7, 12 / (t**2 - 7)
assert 3 < left < t < right < Q(7, 2)
assert a + b > 1
for c in (3, left, right, Q(7, 2)):
    support = max(1, c / t, a * c / t + b)
    pure = [
        ((c - 3) * m + (7 - 2 * c) * l) / t**k
        for k, (m, l) in enumerate(((2, 1), (7, 3), (21, 10), (73, 33)))
    ]
    assert pure == [1, c / t, (c + 7) / t**2, a * c / t + b]
    slack = []
    for k in range(4):
        for i in range(k + 1):
            bound = sum(
                comb(i, j) * a ** (i - j) * b**j * pure[k - j] for j in range(i + 1)
            )
            assert bound <= support
            if bound < support:
                slack.append(support - bound)
    print("PASS", float(c), "smallest positive slack", float(min(slack)))
