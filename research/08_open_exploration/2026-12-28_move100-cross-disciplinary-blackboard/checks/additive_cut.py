"""Exact finite controls for ternary shifts and the guard example."""
from collections import Counter
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def add(x, y, sign=1):
    return tuple((a+sign*b) % 7 for a, b in zip(x, y))


def box(k, r=1):
    return set(product([i % 7 for i in range(-r, r+1)], repeat=k))


def lifted(A, k):
    Q = box(k)
    assert all(add(x, y, -1) not in Q for x in A for y in A if x != y)
    lift = {add(x, z): z for x in sorted(A) for z in sorted(Q)}
    V = set(lift)
    W = {add(y, add(a, b, -1)) for y in V for a in A for b in A}
    r = Counter(add(x, y, -1) for x in V for y in V)
    energy = Fraction(sum(t*t for t in r.values()), len(V)**3)
    counts = [sum(add(add(x, z), w, -1) in V for w in lift.values())
              for x in A for z in lift.values()]
    mean = Fraction(sum(counts), len(A)*len(V)**2)
    survival = sum(Fraction(1, c) for c in counts)
    assert mean**2 <= energy*Fraction(len(W), len(V))
    assert survival >= len(A)/mean
    return len(V), survival


for k in range(1, 5):
    H = {(0,)*i + (s,) + tail for i in range(k)
         for s in (2, 5) for tail in product((1, 6), repeat=k-1-i)}
    H.add((0,)*k)
    assert len(H) == 2**(k+1)-1
    Q = box(k)
    assert all(add(x, y, -1) not in Q for x in H for y in H if x != y)
    V = {add(x, z) for x in H for z in Q}
    assert box(k, 2) <= V and len(V) == 2*5**k-3**k
    A = set(product((0, 2), repeat=k))
    assert len({add(add(x, y, -1), z) for x in A for y in A for z in Q}) == 7**k
    print(k, "header coordinates,", len(H), "centers,", len(V), "outputs")

diagonal = {(i, 2*i % 7) for i in range(7)}
assert lifted(diagonal, 2) == (49, 7)
for S in ({(0,), (2,)}, {(0, 0), (2, 2)}, diagonal):
    print(len(S), "words, volume and limiting retained count", lifted(S, len(next(iter(S)))))
