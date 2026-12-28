"""Exact arithmetic, physical face checks, and the polynomial deletion lemma."""
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")

# 7/(2*3.25884) < 2^.103 and binary entropy at .103 is below .479.
ratio = F(350000, 325884)
assert ratio**1000 < 2**103
assert 1000**1000 < 2**479 * 103**103 * 897**897
assert F(14142, 10000)**2 < 2
assert ratio**100 < ((F(3, 2)+F(14142, 10000))/2)**19
print("PASS: a < 0.103, h2(a) < 0.479, variable block threshold < 0.19")


def near(x, y, q):
    return (x-y) % q in (0, 1, q-1)


def features(x, free, q):
    # Each component is r + s*sqrt(2).
    v = [(F(0), F(0)) for _ in range(q)]
    if free:
        v[(x-1) % q] = v[(x+1) % q] = (F(1, 2), F(0))
        v[x] = (F(0), F(1, 2))
    else:
        v[(x-1) % q] = v[x] = (F(0), F(1, 2))
    return v


for q in (5, 7):
    for x, y in product(range(q), repeat=2):
        allowed = [i for i in (0, 1) if near(x+i, y, q)]
        if allowed:
            assert len(allowed) == 1 + int(y in (x, (x+1) % q))
        if len(allowed) == 1:
            assert (x+allowed[0]) % q != y
        for f, g in product(range(2), repeat=2):
            prob = F(sum(near(x+i, y+j, q) for i in range(1+f) for j in range(1+g)),
                     (1+f)*(1+g))
            u, v = features(x, f, q), features(y, g, q)
            r = sum(a*c+2*b*d for (a, b), (c, d) in zip(u, v, strict=True))
            s = sum(a*d+b*c for (a, b), (c, d) in zip(u, v, strict=True))
            assert r <= prob and 2*s*s <= (prob-r)**2
            if f == g == 1:
                for p in (F(0), F(1, 7), F(1, 2), F(5, 8), F(1)):
                    t = p*(1-p)
                    law = [1-p, p]
                    actual = sum(law[i]*law[j]*near(x+i, y+j, q) for i, j in product(range(2), repeat=2))
                    assert actual == (1-4*t)*near(x, y, q)+4*t*prob
print("PASS: C5 and C7 face rule, fixed/free domination and bias mixtures")


def deletion(k, d, mass, eps):
    # A face is indexed by a mask of fixed coordinates and a full center.
    # Fixed values are the center bits. Keep the denominator at its original mass.
    live = set(mass)
    marked = []
    for fixed in range(1 << k):
        j = fixed.bit_count()
        if j > d:
            continue
        for center in range(1 << k):
            face = {x for x in mass if not ((x ^ center) & fixed)}
            ball = {x for x in face & live if (x ^ center).bit_count() <= d-j}
            if sum(mass[x] for x in ball) > eps * sum(mass[x] for x in face):
                live -= face
                marked.extend(sorted(ball))
    cols = [i for i in range(1 << k) if i.bit_count() <= d]
    assert len(cols) == sum(comb(k, i) for i in range(d+1))
    pivots = {}
    for x in marked:
        row = sum(1 << i for i, m in enumerate(cols) if x & m == m)
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        assert row
        pivots[row.bit_length()] = row
    assert len(pivots) == len(marked) <= len(cols)
    assert eps * sum(mass[x] for x in mass.keys()-live) <= len(cols)*max(mass.values())


for k in range(1, 7):
    for d in range(k+1):
        for eps in (F(1, 3), F(3, 4)):
            deletion(k, d, {x: (7*x+3) % 11 + 1 for x in range(1 << k)}, eps)
            deletion(k, d, {x: 1 for x in range(1 << k) if x.bit_count() % 2 == 0}, eps)
print("PASS: face deletion and binary interpolation rank through dimension six")


def patterns(size, classes=5):
    if classes == 1:
        yield (size,)
    else:
        for i in range(size+1):
            for tail in patterns(size-i, classes-1):
                yield (i,)+tail


def overlap(d, shift):
    return 2**d[shift+2] if all(abs(i-2-shift) <= 1 or not v for i, v in enumerate(d)) else 0


for b in range(1, 14):
    for d in patterns(b):
        same, plus, minus = (overlap(d, t) for t in (0, 1, -1))
        numerator = 2*same+plus+minus
        kernel4 = 2*bool(same)+bool(plus)+bool(minus)
        assert 4*numerator <= (2**(b+1)+2)*kernel4
    if b <= 9:
        assert F(2, 1)/(1+F(1, 2**b))/ratio**b > F(1049, 1000)
assert 2*F(3317668, 3500000)**13 < 1
print("PASS: correlated blocks, all distance profiles through 13, both rate comparisons")

u, v = F(555, 1000), F(45, 100)
rate_ratio = F(3317668, 3258840)
assert v*u < F(1, 4) and 2*u*u < 1 and u+v < F(3, 4)*(1+2*u*v)
for b in range(1, 36):
    assert (1+2*v) > rate_ratio**b * (1+2*v*u**b)
assert rate_ratio**1000 < (2/(1+u))**72
assert rate_ratio**10000 * u**304 < 1
assert 10000**10000 < 2**1970 * 304**304 * 9696**9696
print("PASS: PSD gain through 35, 0.072 affine dimension and 0.197 bit ceilings")


def hilbert(L, k):
    pivots, increments = {}, [0]*(k+1)
    for m in sorted(range(1 << k), key=int.bit_count):
        row = sum(1 << i for i, x in enumerate(L) if x & m == m)
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        if row:
            pivots[row.bit_length()] = row
            increments[m.bit_count()] += 1
    assert len(pivots) == len(L)
    return increments


assert hilbert([0, 1, 2, 4], 4) == [1, 3, 0, 0, 0]
for offset in range(16):
    for i in range(1, 16):
        for j in range(1, i):
            assert hilbert([offset ^ x for x in (0, i, j, i ^ j)], 4) == [1, 2, 1, 0, 0]
print("PASS: affine planes and a nonaffine four-point restriction")


# Weighted face deletion across multiple batches on all nonempty 3-bit lists.
def weighted(L, k, t):
    capacity = sum(n*t**d for d, n in enumerate(hilbert(L, k)))
    live = set(L)
    total = 0
    for fixed in range(1 << k):
        for center in range(1 << k):
            face = {x for x in L if (x ^ center) & fixed == 0}
            weights = sum(t**(fixed.bit_count()+(x ^ center).bit_count()) for x in face & live)
            # Use a smaller multiplier than the proof to exercise more deletions.
            if weights * len(L) > capacity * len(face):
                total += weights
                live -= face
    assert total <= capacity and live


for bits in range(1, 256):
    weighted([x for x in range(8) if bits >> x & 1], 3, F(1, 2))
for shift in range(7):
    for f, g in product(range(2), repeat=2):
        edges = [(i, (shift+j) % 7) for i, j in product(range(1+f), range(1+g))
                 if near(i, shift+j, 7)]
        # Comparing affine functions at s=0,1 suffices for all s in [0,1].
        if f or g:
            assert 2*sum(i == j for i, j in edges) <= len(edges)
assert F(3, 5)**2 * F(9, 4) < 1 and F(9, 4)**2 > 5
assert F(3, 7)**2 * F(7, 2) < 1
print("PASS: weighted deletion, G08 free bits and rare clique estimates")
