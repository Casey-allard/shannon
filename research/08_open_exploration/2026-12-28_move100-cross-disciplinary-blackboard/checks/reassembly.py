"""Finite controls for REASSEMBLY, SPARSE and LIMIT. No solver required."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions")


def apart(a, b):
    return a is not None and b is not None and (a-b) % 7 in (2, 3, 4, 5)


def sep(x, y):
    return {i for i, (a, b) in enumerate(zip(x, y)) if apart(a, b)}


def cubic(x):
    return 8*x**3-4*x*x-4*x+1


# Positive roots cos(pi/7), cos(3pi/7). Irreducible modulo 3.
assert all(cubic(x) % 3 != 0 for x in range(3))
lo, hi = Q(".90096886"), Q(".90096888")
assert cubic(lo) < 0 < cubic(hi)
assert cubic(Q(".222")) > 0 > cubic(Q(".223"))
assert 2*Q(".223")-1 < 0
T, U = (7*x/(1+x) for x in (lo, hi))
assert U < Q(10, 3)
assert 1/(2*hi) > 4*hi*(1-lo)
assert 2*hi-1 < 1
assert 1-10/T**2 > Q(".09148")
print("Conjugate signs and two-site margin verified")

B = [(i, int(j)) for i, row in enumerate(("02", "4", "02", "4", "16", "3", "5"))
     for j in row]
assert len(B) == 10 and all(sep(x, y) for x, y in combinations(B, 2))
for slot in range(2):
    for size, expected in enumerate((4, 7, 10, None), 1):
        costs = []
        for X in combinations(B, size):
            if all(sep(x, y)-{slot} for x, y in combinations(X, 2)):
                costs.append(sum(any(sep(x, z) <= {slot} for x in X) for z in B))
        assert min(costs, default=None) == expected
        assert not costs or min(costs) > size*U
f = (0, 4, 0, 4, 1, 3, 5)
C = [x+y for x, y in product(B, repeat=2)]
S = [(a, f[a], b, f[b]) for a, b in B]
assert set(S) <= set(C)
assert all(sep(x, y)-{1, 3} for x, y in combinations(S, 2))
assert all(any(sep(x, z) <= {1, 3} for x in S) for z in C)
assert len(S)*T**2 > len(C)
print("Ten double erasures in 100 words and one-site controls verified")

Z = set(range(7))


def cover(S, k):
    return any(S <= set(E) | {(i+1) % 7 for i in E} for E in combinations(Z, k))


for size, bound in enumerate((2, 1, 0), 1):
    for A in combinations(Z, size):
        if all(apart(x, y) for x, y in combinations(A, 2)):
            assert cover({z for z in Z if all(apart(z, x) for x in A)}, bound)
for center in Z:
    for d, cost in [(2, 2), (3, 1)]:
        pair = {(center+d) % 7, (center-d) % 7}
        assert cover(pair, cost) and cover(Z-pair, 3)
    far = {z for z in Z if apart(center, z)}
    assert cover(far, 2) and cover(Z-far, 2)
print("Orbit clique covers and singleton cases verified")

tree = []
for idx, x in enumerate(B):
    for y in B:
        tree.append(x+(None,)*(2*idx)+y+(None,)*(18-2*idx))
for x, y in combinations(tree, 2):
    S = sep(x, y)
    mismatch = {i for i in range(len(x)) if (x[i] is None) != (y[i] is None)}
    assert S and len(S) <= 2 and (S <= {0, 1}) == (len(mismatch) == 4)
for s in range(5):
    counts = Counter(A for x in tree for A in combinations(
        [i for i, a in enumerate(x) if a is not None], s))
    assert sum(counts.values()) == len(tree)*comb(4, s)
print("Private tree separations and occupied incidence counts verified")


# Equation (6), including the lower factor at a mandatory separator.
for r in (Q(13, 4), Q(3317, 1000), T):
    t = 1/r
    v = (1-t)/2
    for d, sets, probs, g in [
        (1, [(0,), (2, 3), (-2, -3)], (t, v, v), (r-1)/2),
        (2, [(0, 1), (0, -1), (3, -3)], (t, t, 1-2*t), r-2),
        (3, [(0,), (1, 2), (-1, -2)], (t, v, v), (r-1)/2),
    ]:
        assert sum(probs) == 1 and min(probs) > 0
        for clique in sets:
            assert all(not apart(a, b) for a, b in combinations(clique, 2))
        for b in range(-3, 4):
            scale = r*sum(p for clique, p in zip(sets, probs) if b in clique)
            if abs(b) == d:
                assert scale == 0
            else:
                assert scale >= (g if apart(0, b) else 1)
assert 1-2/(T-1) > Q(".137") and 1-1/(T-2) > Q(".241")
print("All three component clique laws and mandatory separator prices verified")


# Root graph and common neighbors for the exclusive-edge coloring.
def dist(a, b):
    return min((a-b) % 7, (b-a) % 7)


root_color = {3*i % 7: (i % 2 if i < 6 else 2) for i in range(7)}
for a in Z:
    allowed = {b for b in Z if apart(a, b)}
    assert allowed == {(a+i) % 7 for i in (2, 3, 4, 5)}
    for b, c in combinations(allowed, 2):
        if apart(b, c):
            assert ((b-a) % 7 <= 3) != ((c-a) % 7 <= 3)
    b = (a+3) % 7
    assert root_color[a] != root_color[b]
    assert {c for c in allowed if apart(b, c)} == {(a+5) % 7}
    assert dist(a, (a+5) % 7) == dist(b, (a+5) % 7) == 2

private = [(a,)+tuple(0 if a == i else 3 if a == (i+1) % 7 else None
                      for i in range(7)) for a in range(7)]
for x, y in combinations(private, 2):
    assert sep(x, y)
    delta = [dist(a, b) for a, b in zip(x, y) if a is not None and b is not None]
    assert not (1 in delta and 2 in delta and 3 not in delta)
    if dist(x[0], y[0]) == 2:
        assert sep(x, y) == {0}
        assert any(a is None and b is not None for a, b in zip(x, y))
        assert any(a is not None and b is None for a, b in zip(x, y))
for size, target in enumerate([5, 7, None], 1):
    costs = [sum(any(sep(x, z) <= {0} for x in S) for z in private)
             for S in combinations(private, size)
             if all(sep(x, y)-{0} for x, y in combinations(S, 2))]
    assert min(costs, default=None) == target
for i in (0, 1):
    edges = [(x, y) for x, y in combinations(B, 2)
             if sep(x, y) == {i} and dist(x[i], y[i]) == 2 and x[1-i] != y[1-i]]
    assert edges
    largest = max(k for k in range(11) for S in combinations(B, k)
                  if not any(x in S and y in S for x, y in edges))
    assert largest == 6 <= 3*3
print("Root colors, private-site obstruction and ten-word record checked")
