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
    one_upper = sum(Q[i][1] * Q[3 * (i - j) % 7][1] * T1 / (1 + 2 * u0) for i in (1, 6))
    assert lower > F(".0803516") + F(".101614") * one_upper
assert F(".0803516") + F(".101614") * F(".062") > F(".08665")
print("PASS one-site entropy cost affine bound and .08665 nats")


def neglog(x):
    """Enclose -log(x) using the positive atanh series and a geometric tail."""
    assert 0 < x <= 1
    v = (1 - x) / (1 + x)
    lower = 2 * sum(v**k / k for k in range(1, 50, 2))
    return lower, lower + 2 * v**51 / (51 * (1 - v * v))


def entropy_term(lo, hi):
    return lo * neglog(hi)[0], hi * neglog(lo)[1]


al, ah = 2 * b[0] / (1 + 2 * u1), 2 * b[1] / (1 + 2 * u0)
bl, bh = 2 * c[0] / (1 + 2 * u1), 2 * c[1] / (1 + 2 * u0)
terms = [(1 - ah - bh, 1 - al - bl, a), (al, ah, b), (bl, bh, c)]
rate_lo = sum(x * neglog(q[1])[0] for x, _, q in terms)
rate_hi = sum(y * neglog(q[0])[1] for _, y, q in terms)
assert F(".78098") < rate_lo < rate_hi < F(".78100")
assert neglog(1 / F("2.18363"))[1] < rate_lo
assert entropy_term(al, ah)[1] + entropy_term(1 - ah, 1 - al)[1] < rate_lo
signed = (
    entropy_term(bl, bh)[1] + entropy_term(1 - bh, 1 - bl)[1] + bh * neglog(F(1, 2))[1]
)
assert signed < F(".66984") < rate_lo
menu = (
    (al + bl) * neglog(F(1, 2))[0]
    + bl * neglog(bh / (1 - ah))[0]
    + (1 - ah - bh) * neglog(1 - bl / (1 - al))[0]
)
assert menu > F(".83")
print("PASS ambient rate, mask ceilings and single-center menu")

# Shifted clique estimate. The 367 words are checked in degree.py.
q = F(".15")
sl, sh = bl + q * al, bh + q * ah
l2, h2 = neglog(F(1, 2))
hql, hqh = [
    sum(v) for v in zip(entropy_term(q, q), entropy_term(1 - q, 1 - q), strict=True)
]
il = entropy_term(sl, sh)[0] + entropy_term(1 - sh, 1 - sl)[0] + sl * l2 - ah * hqh
ih = entropy_term(sl, sh)[1] + entropy_term(1 - sh, 1 - sl)[1] + sh * h2 - al * hql
assert ih + F(".019") < rate_lo
assert al * (q * l2 + (1 - q) * neglog(u1)[0]) + il - rate_hi > F(".106")
# log(T/367^(1/5)) = log(T/4) + log(1024/367)/5
gap = neglog(F(367, 1024))[1] / 5 - neglog(T1 / 4)[0]
assert gap < F(".0182")
assert gap + sh * neglog(2 / (1 + 2 * u1))[1] < F(".034")
assert (1 + a[1]) / 2 < 1 - F(".019")
assert al > F(3, 8) and ah + bh < 1


def guard_dist(x, y):
    return sorted(
        min((i - j) % 7, (j - i) % 7) for i, j in zip(x, y, strict=True) if (i - j) % 7
    )


left = []
right = []
for k in range(17):
    x = [0] * 25
    x[:2] = [min(k, 3) + int(k > 4 and k % 2 == 1), int(k >= 4)]
    if k in (0, 16):
        y = x.copy()
        y[:2] = [2, 6] if k == 0 else [1, 2]
    else:
        x[2 + (k - 1) // 2] = x[2 + k // 2] = 2
        y = x.copy()
        y[0] += 1
        y[9 + k] = 2
    assert guard_dist(x, y) == [1, 2]
    if left:
        assert guard_dist(left[-1], x) == [1, 2]
    left.append(x)
    right.append(y)
guards = left + right
for index, x in enumerate(guards):
    for y in guards[:index]:
        assert max(guard_dist(x, y)) >= 2
assert {2 * k % 7 for k in range(-3, 4)} == set(range(7))
assert [
    sum(0 in (j, (j + 1) % 7) and x in ((j + 2) % 7, (j + 3) % 7) for j in range(7))
    for x in range(7)
] == [0, 1, 2, 1, 0, 0, 0]
print("PASS alignment exponents, clique counts and all 561 guard pairs")

assert F(".42") * (1 + 2 * u1) < 1 - F(".019")
ratio = (
    (1 - 2 * sh) * neglog(1 / (1 + 2 * u0))[0]
    - sh * F(".019")
    - (1 - al - bl) * neglog(F(".42"))[1]
    - ah * (1 - q) * neglog(F(".29") / u1)[1]
    + (q * al + sl) * l2
)
assert ratio > F(".033")
print("PASS alignment contamination ratio exponent above .033")

# Three pair measurements. Independent of the choice of word law.
gamma_upper = (1 + 2 * u1) * u1 / (1 + cos1[0] * u0)
lam_upper = 16 * gamma_upper / (15 + gamma_upper)
assert lam_upper < F(".706")
assert (15 + a[1]) / 16 < 1 - F(".019")
assert 2 * u1 * lam_upper**32 < F(".0000162")
assert 2 * u1 * lam_upper**64 < F("2.34e-10")
print("PASS three-energy Fourier interpolation and translated tree cap")

# G136 split and last active harmonic branching comparisons.
assert 2 * c[1] < u0 and 2 * a[0] > 1 and 2 * b[0] > u1
assert (1 + 2 * u1) ** 3 < 10 and 10**5 < 367**2
assert (T1 * (15 + a[1]) / 16) ** 5 < 367
print("PASS channel split and prefix branching controls")
