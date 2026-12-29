"""Exact five-group substitution, including variable stopping and upper control."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod

if not __debug__:
    raise ValueError("Assertions required")


def sep(u, v):
    return any((x - y) % 5 in (2, 3) for x, y in zip(u, v))


# Groups in 0,1,2,3,4 order and the common prefix family.
groups = [
    [(0, 3), (3, 0)],
    [(1, 3), (2, 1)],
    [(2, 2)],
    [(3, 3)],
    [(4, 2), (3, 4)],
    [(0, 0)],
]
for i, g in enumerate(groups):
    assert all(sep(x, y) for x, y in combinations(g, 2))
    for j in range(i):
        if i == 5 or (i - j) % 5 in (2, 3):
            assert all(sep(x, y) for x, y in product(g, groups[j]))
pairs = [(i, (2 * i + 3) % 5) for i in range(5)]
assert all(sep(x, y) for x, y in combinations(pairs, 2))

r0 = F("335.5100")
h, z = 330 / r0, 5 / r0
n = 36
a, b = n * z * h ** (n - 1), h**n
s = z * z * sum((j - 1) * h ** (j - 2) for j in range(2, n + 1))
assert s + ((a + b) ** 2 + a * a) * sum(s**i for i in range(6)) > 1


def down(v):
    return F(int(v * 10**24), 10**24)


r = F("335.516794")


@cache
def go(n):
    if n == 1:
        return 330 / r, 5 / r
    h, z = go(n // 2)
    v, w = go(n - n // 2)
    t = z * w
    f = sum(t**i for i in range(6))
    return down(h * v * f), down((h * w + z * v) * f)


h, z = go(42)
assert (h + z) ** 2 + z**2 > 1 + F(1, 10**7)
assert F("3.25878296") ** 5 < 32 + r


@cache
def y(n):
    if n == 1:
        return F("335.559604") / 330
    j = n // 2
    value = y(j) * y(n - j) - F(j * (n - j), 66**2)
    assert value > 0
    return value


assert F("3.18004357") < 2 * y(33) < F("3.18004358")
assert F("3.258858884") ** 5 < F("367.559604")
assert 297 < (3 * y(22)) ** 4 < 298
assert 102 < (2 * y(33)) ** 4 < 103

# sqrt(A)+sqrt(B)>sqrt(2)
t = F("0.86104") / 330
A, B = 1 - t, 66 * t * (1 + t)
assert A > 0 and B > 0 and 4 * A * B > (2 - A - B) ** 2
print("PASS Gemini window, recursive rate, 33-leaf threshold, handle")

# Independent row dynamic program on the seven-vertex blowup.
words = list(product(range(5), repeat=2))
allow = [sum(1 << j for j, y in enumerate(words) if sep(x, y)) for x in words]


def visit(left, mask, score, common, weights):
    yield mask, score, common
    while left:
        j = (left & -left).bit_length() - 1
        left ^= 1 << j
        yield from visit(
            left & allow[j],
            mask | (1 << j),
            score + weights[j],
            common & allow[j],
            weights,
        )


allbits = (1 << 25) - 1


def maximum(heavy, square):
    weights = [prod(heavy if j in (2, 3) else 1 for j in w) for w in words]
    R = list(visit(allbits, 0, 0, allbits, weights))
    assert len(R) == 1411 and max(row[1] for row in R) == square
    adj = [[j for j, (t, _, _) in enumerate(R) if t & c == t] for s, p, c in R]
    assert sum(map(len, adj)) == 15171
    best = 0
    for start, (_, w, _) in enumerate(R):
        a = {start: w}
        for f in [1, heavy, heavy, 1]:
            b = {}
            for i, v in a.items():
                for j in adj[i]:
                    t = v + f * R[j][1]
                    if b.get(j, -1) < t:
                        b[j] = t
            a = b
        best = max(best, max(a[i] for i in adj[start]))
    return best


assert maximum(2, 10) == 31
assert maximum(3, 17) == 70
print("PASS weighted square 10 and cube 31, square 17 and cube 70")
