"""Independent decimal replay of a signed activation. Proof in ONE_SPIKE.md."""

from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise ValueError("Assertions required")
getcontext().prec = 64
q = D(".9")
for _ in range(7):
    q -= (8 * q**3 - 4 * q**2 - 4 * q + 1) / (24 * q**2 - 8 * q - 4)
u = 1 / (2 * q)
T = 7 / (1 + 2 * u)
cosine = [D(1), -q]
for _ in range(5):
    cosine.append(-2 * q * cosine[-1] - cosine[-2])
b0 = [(1 + 2 * u * c) / 7 for c in cosine]
tol = D("1e-52")
# Two independent guard values and a two-letter suffix. One signed cell.
U = D(1) / 49
mass = {}
for i, j in product(range(7), repeat=2):
    g = 2 * u.sqrt() * cosine[i] / 49
    if i == 0:
        g += 2 * (u / T).sqrt() * cosine[j] / 7
    mass[0, i, j] = (U + D(2).sqrt() * g) / 2
    mass[2, i, j] = U / 2
assert abs(sum(mass.values()) - 1) < tol and min(mass.values()) < 0
corr = {}
for x, fx in mass.items():
    for y, fy in mass.items():
        key = tuple((b - a) % 7 for a, b in zip(x, y, strict=True))
        corr[key] = corr.get(key, D(0)) + fx * fy
for a, i, j in product(range(7), repeat=3):
    expected = D(0)
    if a == 0:
        expected = b0[i] * (b0[j] if i == 0 else D(1) / 7) / 2
    elif a in (2, 5):
        expected = U / 4
    value = corr.get((a, i, j), D(0))
    assert abs(value - expected) < tol and value > -tol
    if {a, i, j} <= {0, 1, 6}:
        assert abs(value - (1 / (2 * T**2) if a == i == j == 0 else 0)) < tol
print("PASS signed 98-term example, all 343 displacements (decimal replay)")

# Exact comparison at x=7/100 after exponentiating and raising to 100.

lo, hi = F("0.90096886"), F("0.90096888")
assert 8 * lo**3 - 4 * lo**2 - 4 * lo + 1 < 0 < 8 * hi**3 - 4 * hi**2 - 4 * hi + 1
upper_u = 1 / (2 * lo)
upper_theta = 7 * hi / (1 + hi)
upper_kappa = (1 + 2 * upper_u**2) / 7
x0 = F(7, 100)
assert 2 * upper_u * (1 - x0) > x0
assert (upper_theta * upper_kappa) ** 100 * (2 * upper_u) ** 7 < x0**7 * (1 - x0) ** 93
assert upper_theta**100 * upper_u**7 < F("3.184") ** 100
print("PASS rational all-phase clipping rate below 3.184")
