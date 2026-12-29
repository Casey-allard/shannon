"""Free positions after fixing part of a maximum C7 square packing."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

V = list(product(range(7), repeat=2))
E = [
    sum(
        1 << i
        for i, x in enumerate(V)
        if any(2 <= (a - b) % 7 <= 5 for a, b in zip(x, y))
    )
    for y in V
]


def extend(v, k, c):
    if not k:
        yield c
        return
    while v.bit_count() >= k:
        b = v & -v
        v -= b
        yield from extend(v & E[b.bit_length() - 1], k - 1, c | b)


def bits(s):
    while s:
        b = s & -s
        s -= b
        yield b.bit_length() - 1


def color(v, classes):
    if not v:
        return True
    a = max(bits(v), key=lambda i: (E[i] & v).bit_count())
    for j, C in enumerate(classes):
        if E[a] & C:
            continue
        if color(v ^ (1 << a), classes[:j] + [C | (1 << a)] + classes[j + 1 :]):
            return True
        if not C:
            break
    return False


MAX = list(extend(E[0], 9, 1))
assert len(MAX) == 200
for k, expected in enumerate((1521, 6364, 12642, 13734), 2):
    Z = set()
    for c in MAX:
        for L in combinations(bits(c), 10 - k):
            v = (1 << 49) - 1
            for i in L:
                v &= E[i]
            if v in Z:
                continue
            Z.add(v)
            assert color(v, [0] * k)
    assert len(Z) == expected
    print(k, len(Z), "colorable residuals")
L = (0, 2, 14, 16)
v = (1 << 49) - 1
for i in L:
    v &= E[i]
assert next(extend(v, 6, 0), None)
assert not color(v, [0] * 6) and color(v, [0] * 7)
print("four fixed positions, six remaining messages, seven colors necessary")

# Even after permitting full strips valued at three positions each.
L = (2, 11, 38, 47)
v = (1 << 49) - 1
for i in L:
    v &= E[i]
assert next(extend(v, 6, 0), None)
strips = [
    sum(1 << i for i, x in enumerate(V) if (x[j] - t) % 7 < 2)
    for j in range(2)
    for t in range(7)
]
assert not color(v, [0] * 6)
for strip in strips:
    assert not color(v & ~strip, [0] * 3)
    assert all(v & ~(strip | other) for other in strips)
print("six positions need more than straight strips and cliques at cost six")


# Independent generation by cyclic rows. Each row and adjacent row pair
# must have distinct nonadjacent columns, with total size ten.
def apart(m):
    return not m & ((m << 1) | (m >> 6))


rows = [i for i in range(128) if apart(i)]
after = {i: [j for j in rows if not i & j and apart(i | j)] for i in rows}


def cyclic(prefix, need):
    if len(prefix) == 7:
        if not need and prefix[0] in after[prefix[-1]]:
            yield sum(mask << (7 * i) for i, mask in enumerate(prefix))
        return
    for mask in after[prefix[-1]]:
        left = need - mask.bit_count()
        r = 6 - len(prefix)
        if 0 <= left <= 3 * ((r + 1) // 2):
            yield from cyclic(prefix + [mask], left)


row_max = {s for i in rows if i & 1 for s in cyclic([i], 10 - i.bit_count())}
assert row_max == set(MAX)

# A color class fits inside a wrapped 2 x 2 box. Cover a specified
# remaining cell and recurse on positions outside the chosen box.
boxes = [
    sum(1 << (7 * ((i + a) % 7) + (j + b) % 7) for a, b in product(range(2), repeat=2))
    for i, j in V
]


@lru_cache(None)
def cover(s, k):
    if not s:
        return True
    if s.bit_count() > 4 * k:
        return False
    return any(cover(s & ~box, k - 1) for box in boxes if box & s & -s)


for c in row_max:
    for k in range(2, 6):
        for L in combinations(bits(c), 10 - k):
            left = (1 << 49) - 1
            for i in L:
                for box in boxes:
                    if box & (1 << i):
                        left &= ~box
            assert cover(left, k)
assert not cover(v, 6)
print("PASS independent cyclic rows and square covers")

# G145. Integer tables are twice the Gram entries.
for j in range(7):
    u0 = {0, 6}
    uj = {j, (j - 1) % 7}
    v0 = {0, 1, 5, 6}
    vj = {(a + j) % 7 for a in v0}
    assert len(u0 & uj) == (2, 1, 0, 0, 0, 0, 1)[j]
    assert len(u0 & vj) == (2, 2, 1, 0, 0, 1, 2)[j]
    assert len(v0 & vj) == (4, 3, 2, 1, 1, 2, 3)[j]

# Verify the density thresholds without rounding sqrt(10) or logarithms.
# cos(pi/7) is the largest root of the cubic, increasing above .9.
lower, upper = F(331766, 100000), F(331767, 100000)
for T, sign in [(lower, -1), (upper, 1)]:
    q = T / (7 - T)
    assert q > F(9, 10) and sign * (8 * q**3 - 4 * q**2 - 4 * q + 1) > 0
assert 15 * upper + 7 / lower < 16 * F(3258, 1000)
for target, avg, cuts in [(F(23, 7), 1734, 1886), (lower, 2183, 2363)]:
    assert target**2 > 10 * (1 + F(9, 40) * F(avg, 10000)) ** 2
    assert (target**2 / 10) ** 10000 > F(49, 40) ** (2 * cuts)
print("PASS incidence tables and density thresholds")
