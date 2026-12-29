"""Exact bounds for the directed forecast perturbation."""

from fractions import Fraction as F

if not __debug__:
    raise ValueError("Assertions required")


def cubic(x):
    return 8 * x**3 - 4 * x * x - 4 * x + 1


l, h = map(F, [".90096886790241", ".90096886790243"])
assert cubic(l) < 0 < cubic(h)
u0, u1 = 1 / (2 * h), 1 / (2 * l)
T0, T1 = 7 / (1 + 2 * u1), 7 / (1 + 2 * u0)
cos1, cos2 = (
    (4 * l * l - 2, 4 * h * h - 2),
    (1 + 2 * h - 4 * h * h, 1 + 2 * l - 4 * l * l),
)
# Eigenvalues of the Schur remainder on frequencies one and two.
p = 1 + u0 * cos1[0]
assert p - ((1 + 2 * u1) * u1) ** 2 / p > F(".75")
assert 1 + u1 * cos2[0] > F(".75")


def entry(L, H):
    y = [1 + u * x for u in (u0, u1) for x in (L, H)]
    return min(y) / T1, max(y) / T0


a, b, c = entry(2, 2), entry(*cos1), entry(*cos2)
z = (0, 0)
Q = [a, b, c, z, z, c, b]
r = [F(x, 10**7) for x in (1203769, -908259, -311421, 1948046, 80092, -2092260, 80033)]
assert sum(r) == 0
slope = F(".198")
tau = F(".117")
cost = [0, slope, 0, 0, 0, 1, slope]
norm = 0
for i, (q, loss) in enumerate(zip(Q, cost, strict=True)):
    values = [r[i] + u * (r[i - 1] + r[(i + 1) % 7]) for u in (u0, u1)]
    assert min(values) > max(x * (tau - loss) for x in q)
    if q[0]:
        assert max(map(abs, values)) < q[0]
    norm += max(x * x for x in values)
assert 7 * norm < F(".75")
eps = F(1, 20000)
assert eps * (tau - slope * F(".483435") - F(".021")) - 2 * eps**2 > F(".000000008")
print("PASS nonnegative perturbation, residual and sign error exponent")

# Concavity reduces the one-site entropy cost to seven vertices.
for j in range(7):
    lower = 0
    for i, (q, _) in enumerate(Q):
        lo, hi = Q[3 * (i - j) % 7]
        if not q or not lo or i == j:
            continue
        lo = lo * T0 / (1 + 2 * u1)
        hi = hi * T1 / (1 + 2 * u0)
        assert 0 < lo <= hi < 1
        v = (1 - hi) / (1 + hi)
        lower += q * lo * 2 * sum(v**k / k for k in range(1, 24, 2))
    assert lower > F(".0803")
print("PASS one-site entropy cost above .0803 nats")
