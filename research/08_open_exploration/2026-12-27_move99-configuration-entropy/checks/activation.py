"""Exact small checks for the anchored count, shared guards and split histories."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O")


def exp_lower(x):
    return sum(x**k/factorial(k) for k in range(6))


def cubic(u):
    return 1-u-2*u*u+u**3


lo, hi = F(5549581, 10**7), F(5549582, 10**7)
assert cubic(lo) > 0 > cubic(hi)
assert 7/(1+2*lo) < F(325884, 100000)*exp_lower(F(18, 1000))
assert (2*hi)**31 * 1000**1000 < 31**31 * 969**969 * exp_lower(F(142, 1000))**1000
# exp(.018) < 1/(1-.018)
assert hi**31 < (1-F(18, 1000))**1000
assert 2*F(160, 1000) < F(47, 100)*2*(F(1, 3)+F(1, 81))
assert 5**5 > 2**4 * 2**2 * 3**3 and 5**5 < 2**4 * 4**4
# tau = 1/1000. Prove exp(25b) > 2*10^6, hence A < 26.
assert hi**25 * 2*10**6 < 1
assert 2*(F(1, 3)+F(1, 81)) > F(69, 100) and exp_lower(F(694, 1000)) > 2
# h(.001) < .001*(log(1000)+1) < .008
assert exp_lower(F(1))**7 > 1000
assert (26*F(8, 1000)+F(3, 1000))/F(69, 100) < F(31, 100)
assert 26*F(694, 1000)/256+F(3, 1000) < F(74, 1000)
print("PASS: simultaneous deletion and 256-axis thresholds")
print("PASS: anchored count constants and G04 mean versus conditional exponent")


def near(x, y, q):
    return (x-y) % q in (0, 1, q-1)


# Exhaust all spanning subsets and both target constructions on this
# small binary example. The asymptotic minimum distance is a separate proof.
cols = [1, 2, 3, 1, 2, 3]
p = len(cols)
words = range(1 << p)
all_bits = (1 << p)-1


def syndrome(a):
    v = 0
    for j, col in enumerate(cols):
        if (a >> j) & 1:
            v ^= col
    return v


def letters(g, b):
    return tuple(2*((g >> i) & 1)+((b >> i) & 1) for i in range(p))


count = 0
for S in words:
    reps = {syndrome(v): v for v in words if v & S == v}
    if len(reps) < 4:
        continue
    for g in words:
        for c in range(4):
            if c == syndrome(g):
                continue
            y = g ^ reps[syndrome(g) ^ c]
            assert y != g and syndrome(y) == c
            for free in (S, all_bits):
                a, b = letters(g, g ^ S), letters(y, y ^ free)
                assert all(near(u, v, q) for u, v in zip(a, b) for q in (5, 7))
                count += 1
print("PASS:", count, "coupled guard pairs, including fully free targets")


def legal(positions, q):
    return all(any(not near(u, v, q) for u, v in zip(x, y))
               for x, y in combinations(positions, 2))


# Enumerate an adaptive two-step tree. Separate the words on different
# branches even if later moves would create cross-branch conflicts.
def leaves(C, unused, q):
    if not unused or not C:
        yield (tuple(sorted(C)),)
        return
    i = unused[sum(x[0] for x in C) % len(unused)]
    children = []
    for side in (0, 1):
        part = [x for x in C if x[1] % 2 == side]
        outputs = []
        for bits in product(range(2), repeat=len(part)):
            moved = [tuple((a+b*(j == i)) % q for j, a in enumerate(x))
                     for x, b in zip(part, bits)]
            if legal(moved, q):
                outputs.extend(leaves(moved, tuple(j for j in unused if j != i), q))
        children.append(outputs)
    for a, b in product(*children):
        yield a+b


for q in (5, 7):
    base = [(j, ((q+1)//2*j) % q) for j in range(q)]
    assert legal(base, q)
    records = list(leaves(base, (0, 1), q))
    assert len(records) == len(set(records)) > 1
    for record in records:
        hits = [next(x for x in base if all((b-a) % q in (0, 1) for a, b in zip(x, y)))
                for cell in record for y in cell]
        assert sorted(hits) == base
    print("PASS: C%d, %d distinct adaptive split histories" % (q, len(records)))
