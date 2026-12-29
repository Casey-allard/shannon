"""Exact star deletion certificates. Pure integer arithmetic, no solver."""

from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")


def lee(x):
    return min(x % 7, -x % 7)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def half(q):
    return q < tuple(-x % 7 for x in q)


D = [
    x
    for x in product(range(7), repeat=2)
    if lee(x[0]) <= 2 and lee(x[0]) + lee(x[1]) <= 3
]
forms = [x for x in product(range(7), repeat=2) if half(x)]
J = (-1, 0, 1)
O = list(product(range(7), repeat=3))


def local(rows):
    return all(any(lee(dot(h, x)) > 1 for h in rows) for x in D[1:])


def covered(rows):
    box = list(product(J, repeat=len(rows)))
    return {
        tuple((a + b) % 7 for a, b in zip(s, t))
        for x in D
        for s in [tuple(dot(h, x) for h in rows)]
        for t in box
    }


pairs = [t for t in combinations_with_replacement(forms, 2) if local(t)]
assert len(pairs) == 12 and all(len(covered(t)) == 49 for t in pairs)
masks = {
    u: sum(1 << i for i, x in enumerate(O) if lee(dot(u, x)) <= 1) for u in O if half(u)
}
assert len(masks) == 171
counts = Counter()
missed = {}
for t in combinations_with_replacement(forms, 3):
    if not local(t):
        continue
    W = covered(t)
    missing = sum(1 << i for i, x in enumerate(O) if x not in W)
    width = min(
        (sum(a != 0 for a in u) for u, mask in masks.items() if not mask & missing),
        default=4,
    )
    counts[width] += 1
    if width == 4:
        missed[t] = W
assert counts == {1: 560, 2: 277, 3: 77, 4: 2}, counts
exception = ((2, 1), (2, 2), (2, 4))
reflected = tuple(sorted((a, -b % 7) for a, b in exception))
assert set(missed) == {exception, reflected}
W = missed[exception]
assert {x[::-1] for x in W} == missed[reflected] and len(W) == 299
print("Separating pairs", len(pairs), "cubic counts", counts)

# Translation kernel. y is the total weight of both opposite offsets.
offsets = [x for x in O if x in W and half(x)]
y = [
    1490075,
    886495,
    756782,
    1344886,
    899032,
    607399,
    729259,
    752410,
    760126,
    1103073,
    451307,
    487497,
    753920,
    716059,
    667775,
    276456,
    348592,
    541758,
    494462,
    446325,
    994124,
    623073,
    667775,
    1051062,
    1063404,
    1038454,
    893188,
    584069,
    698428,
    1103073,
    1159516,
    1080987,
    656755,
    772894,
    918420,
    1243807,
    1490075,
    1198612,
    805782,
    321172,
    452711,
    549176,
    698428,
    899032,
    723420,
    410540,
    318891,
    584701,
    374362,
    451564,
    776460,
    470156,
    659122,
    603033,
    158945,
    446325,
    661905,
    558041,
    158945,
    253821,
    775723,
    1080548,
    753521,
    470156,
    494462,
    558041,
    651402,
    860499,
    966769,
    753521,
    374362,
    716059,
    1063404,
    1050791,
    846875,
    645391,
    408686,
    549176,
    760126,
    1080987,
    1036808,
    839695,
    796407,
    658760,
    918420,
    886495,
    805782,
    476770,
    384399,
    794420,
    1022954,
    584069,
    607399,
    410540,
    -57879,
    397586,
    658760,
    246680,
    557774,
    408686,
    -57879,
    -117770,
    344125,
    796407,
    893188,
    729259,
    321172,
    246680,
    181324,
    407504,
    645391,
    623073,
    487497,
    318891,
    775723,
    905322,
    1011877,
    966769,
    603033,
    348592,
    451564,
    860499,
    903559,
    1011877,
    1080548,
    776460,
    541758,
    659122,
    846875,
    497755,
    407504,
    557774,
    584701,
    753920,
    994124,
    839695,
    472714,
    344125,
    397586,
    452711,
    752410,
    1038454,
    384399,
    284191,
    558635,
    794420,
    772894,
    756782,
    656755,
]
assert len(y) == len(offsets) == 149
unit = 10**9
v = [unit, 623489802, -222520934, -900968868, -900968868, -222520934, 623489802]


def poly(x):
    return 8 * x**3 + 4 * unit * x**2 - 4 * unit**2 * x - unit**3


assert all(poly(x - 2) * poly(x + 2) < 0 for x in v[1:4])
diagonal = 10**6 + 100
margin = min(
    diagonal * unit + sum(a * v[dot(k, x) % 7] - 2 * abs(a) for a, x in zip(y, offsets))
    for k in O
)
assert margin > 0
price = F(343 * diagonal, diagonal + sum(y))
print("Positive margin", margin, "exceptional theta upper", price)
assert 0 < price < F(3389, 1000)

low, high = (F(7 * c, unit + c) for c in (-v[3] - 2, -v[3] + 2))
# 1.86775 < rho = 3 log_T(7)-3 < 1.868.
assert high**19471 < 7**12000 and low**1217 > 7**750
# 3 - rho - log_T(3.389) > 0.114
assert (low**6 / (343 * F(3389, 1000))) ** 500 > high**57

# Normalize each exceptional board by its own reflection and sign choices.
# On common rows keep relative signs. Simultaneous reversal of one
# board normalizes the first relative sign.
from itertools import permutations

for r in (1, 2, 3):

    def images(rows):
        return [
            tuple(dot(h, x) for h in rows[:r])
            for x in D[1:]
            if all(lee(dot(h, x)) <= 1 for h in rows[r:])
        ]

    for a, b, tail in product(
        permutations(exception), permutations(exception), product((-1, 1), repeat=r - 1)
    ):
        signs = (1,) + tail
        assert any(
            all(lee(s + i * t) <= 1 for s, t, i in zip(x, y0, signs))
            for x, y0 in product(images(a), images(b))
        )
assert (F(186775, 100000) + 4 * F(114, 1000)) / (1 + 2 * F(114, 1000)) > F(18923, 10000)
print("Exceptional triples cannot overlap. Pair rate strictly above 1.8923 verified")

# G57 controls
assert [x for x in D if all(lee(dot(h, x)) <= 1 for h in ((2, 1), (2, -1)))] == [
    (0, 0),
    (0, 1),
    (0, 6),
]
assert all(((0, 2), h) in pairs for h in ((2, 1), (2, 3)))
assert all((lee(2 * (a - b)) <= 1) == (a == b) for a, b in product(J, repeat=2))
