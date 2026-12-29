"""Rational bounds for two partner tests. No floating point inputs."""

import json
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")


def poly(q):
    return 8 * q**3 - 4 * q * q - 4 * q + 1


l, h = map(F, [".90096886790241", ".90096886790243"])
assert poly(l) < 0 < poly(h)
u0, u1 = 1 / (2 * h), 1 / (2 * l)
w0, w1 = 1 + 2 * u0, 1 + 2 * u1
d0, d1 = 4 * l - 2, 4 * h - 2
e0, e1 = 2 - 2 * h, 2 - 2 * l
s0, s1 = F("1.41421356"), F("1.41421357")
assert s0 * s0 < 2 < s1 * s1
t0 = (1 + u1 * (1 + 2 * h - 4 * h * h)) / (7 / w0)
t1 = (1 + u0 * (1 + 2 * l - 4 * l * l)) / (7 / w1)
a0, a1 = 1 - d1 * t1, 1 - d0 * t0
b0, b1 = u0 - e1 * t1, u1 - e0 * t0
assert F(".22697") < t0 < t1 < F(".22698")
assert b0 > F(".5")


def path(a, b, t, tu, x, i, m, b_lower):
    assert a >= 2 * tu + x * x / (4 * t) and a >= 2 * x + (2 - s0) * tu
    assert b_lower <= b and b_lower / x > 2 * u1
    assert (a + s1 * tu) ** i.denominator * (b / x) ** i.numerator < m**i.denominator


# Q at the Fourier endpoint. Use an upper diagonal in the cost.
assert a0 > 2 * t1 + F(".251") ** 2 / (4 * t0) and a0 > 2 * F(".251") + (2 - s0) * t1
path(a1, b1, t0, t1, F(".251"), F(".062"), 1, b0)
imax = F(".483435")
assert 2 * b1 / w0 < imax
jlo = d0 * t0 - (d1 * t1 - e0 * t0 * a0 / b1) * imax
jhi = d1 * t1 - (d0 * t0 - e1 * t1 * a1 / b0) * F(".062")
assert F(".21514") < jlo < jhi < F(".345")


def log_lower(x):
    assert x > 1
    z = (x - 1) / (x + 1)
    return 2 * sum(z**k / k for k in range(1, 41, 2))


# j = d*t - (d*t-e*t*a/b)*i. Bound affine cost at each end.
assert d1 * t1 < F(".365") and d0 > e1 * a1 / b0
for i in [F(0), F(".062"), imax]:
    j = d0 * t0 - (d1 * t1 - e0 * t0 * a0 / b1) * i
    assert t1 < a1 and 0 < j < 1 - i
    val = (
        (1 - i - j) * log_lower(1 / a1) + i * log_lower(1 / b1) + j * log_lower(1 / t1)
    )
    assert sum(val**j / factorial(j) for j in range(14)) > F("2.18363")
print("PASS endpoint type, degree and spectral cutoff")

# Entrywise lower approximation of the fractional power.
a, b, t = map(F, [".82990580", ".65713369", ".29825100"])
r = F(".685")
for x, y in zip(
    (a, b, t), (1 - r + r * a0, (1 - r) * u0 + r * b0, r * t0), strict=True
):
    assert x**20 < y**13
c1, c2, c3 = 4 * l * l - 2, 1 + 2 * h - 4 * h * h, -2 * h
assert min(a + b * c1 + t * c2, a + b * c2 + t * c3, a + b * c3 + t * c1) > 0
S = a + 2 * b + 2 * t
v = F(".018")
m = S / w1 / (1 + v + v * v / (2 * (1 - v / 3)))
actual = S * F("3.258858884") / 7
assert actual > m
assert m**20 > F("2.0054") ** 7 and actual**20 > F("2.0061") ** 7
path(a, b, t, t, F(".3275"), F(".027"), m, b)
z = F(".12")
E = max(a / (1 - d1 * z), b / (u0 - e1 * z))
assert E < t / z and E**239 * (t / z) ** 11 < m**250
print("PASS fractional power, mixed counts and both degree thresholds")

# A positive semidefinite test on adaptive products and induced subsets.

a, b, t = map(F, ["1", ".735", ".368"])
assert min(a + b * c1 + t * c2, a + b * c2 + t * c3, a + b * c3 + t * c1) > 0
assert t1 * (d1 - e0 * a0 / b1) < F(".308")
assert t0 * (d0 - e1 * a1 / b0) > F(".30797")
assert d1 * t1 + F(".0001") + F(".00003") < F(".3642")


def neg_lower(z):
    return sum((-z) ** k / factorial(k) for k in range(10))


def neg_upper(z):
    return sum((-z) ** k / factorial(k) for k in range(11))


assert b > neg_upper(F(".308")) and t > neg_upper(F(1))
assert F(".6947") < neg_lower(F(".3642"))

root = Path(__file__).resolve().parents[4]
big = json.loads(
    (root / "external/c7_proof_bundle/certificates/witness_k5_367.json").read_text()
)["words"]
small = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
assert len(big) == 367


def verify(words, power):
    n = len(words[0])
    M = []
    for i, x in enumerate(words):
        assert len(x) == n and all(0 <= v < 7 for v in x)
        row = []
        for j, y in enumerate(words):
            gaps = [abs((v - w + 3) % 7 - 3) for v, w in zip(x, y, strict=True)]
            assert i == j or max(gaps) >= 2
            weight = prod((1000, 735, 368, 0)[z] for z in gaps)
            if weight:
                row.append((j, weight))
        M.append(row)
    v = [1] * len(words)
    bound = (F("2.18") * F(".6947") * 1000) ** n
    for step in range(power + 1):
        w = [sum(v[j] * k for j, k in row) for row in M]
        if step == power:
            assert all(y < bound * x for x, y in zip(v, w, strict=True))
            print("PASS control", len(words), step)
        v = w


verify(big, 1)
verify(small, 5)

# Pure path obstruction to using only the linear combination of distances.
p = F(".364")
assert p < d0 * t0 < d1 * t1 < F(".5")
entropy = (
    p * log_lower(1 / p) + (1 - p) * log_lower(1 / (1 - p)) + p * log_lower(F(2)) / 2
)
assert sum(entropy**j / factorial(j) for j in range(14)) > F("2.185")
assert 1 + s0 * t > F("2.18363") * F(".6947")
print("PASS pure path obstruction")

# Worst prediction cost over the narrowed rectangle.
assert 2 * t1 < a0 < a1 < b0 / u1 < b1 / u0 < 1
jmin = F(".21514")
cost = (
    (1 - imax - jmin) * log_lower(1 / a1)
    + imax * log_lower(u0 / b1)
    + jmin * log_lower(1 / (2 * t1))
)
assert cost > F(".347") and cost + jmin * log_lower(F(2)) > F(".496")
assert sum(F(".694") ** k / factorial(k) for k in range(8)) > 2
print("PASS conditional mask entropy and list cutoff")
