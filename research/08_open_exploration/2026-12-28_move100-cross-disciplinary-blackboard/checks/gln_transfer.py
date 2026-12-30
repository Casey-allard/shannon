"""Integer tests for Phase trace, Pair descent and the gluing example."""
from collections import Counter
from itertools import product, combinations
from math import prod

if not __debug__:
    raise RuntimeError("enable assertions")
Z = range(7)


def separated(x, y):
    return any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))


def counts(code):
    return Counter(tuple((a-b) % 7 for a, b in zip(x, y)) for x, y in product(code, repeat=2))


def histogram(code, v):
    h = [0]*7
    for x in code:
        h[sum(i*j for i, j in zip(x, v)) % 7] += 1
    return h


def center(code):
    s = [sum(t)*pow(len(code), -1, 7) % 7 for t in zip(*code)]
    return [tuple((x-y) % 7 for x, y in zip(w, s)) for w in code]


def trace(a, x):
    c = [1]+[0]*6
    for i, j in zip(a, x):
        for _ in range(i):
            c = [sum(c[(k-b) % 7] for b in range(j)) for k in Z]
    value = 7*c[0]-sum(c)
    assert (value+prod(j**i for i, j in zip(a, x))) % 7 == 0
    return value


P = center([(0, 0, 0), (3, 0, 6), (0, 5, 1)])
Q = center([(0, 0, 0), (5, 0, 5), (3, 1, 3)])
U, V = [[tuple((x+e*y) % 7 for x, y in zip(p, q))
         for p, q in product(P, Q)] for e in (1, -1)]
assert counts(U) == counts(V)
assert all(separated(x, y) for C in (U, V) for x, y in combinations(C, 2))
grid = list(product(Z, repeat=3))
directions = [v for v in grid if any(v) and next(i for i in v if i) == 1]
different = []
for v in directions:
    a, b = histogram(U, v), histogram(V, v)
    cubic = sum((x-y)*i**3 for i, (x, y) in enumerate(zip(a, b))) % 7
    assert bool(cubic) == (a != b)
    if a != b:
        different.append(v)
assert (len(directions), len(different), sum(map(all, different))) == (57, 35, 26)
h = histogram(U, (1, 1, 1))
k = histogram(V, (1, 1, 1))
assert h == [2, 2, 0, 3, 1, 0, 1] and k == [1, 0, 3, 2, 0, 2, 1]
for alt, index, divisor in [(h[-1:]+h[:-1], (1, 6, 6), 1), (k, (1, 2, 6), 7)]:
    diff = [a-b for a, b in zip(alt, h)]
    # 49 times the fake inverse. All ordered pair counts must be unchanged.
    fake = {x: 49*int(x in U)+diff[sum(x) % 7] for x in grid}
    assert sum(fake.values()) == 49*9
    D = counts(U)
    for v in grid:
        assert sum(fake[x]*fake[tuple((i-j) % 7 for i, j in zip(x, v))]
                   for x in grid) == 49**2*D[v]
    t = sum(trace(index, x)*fake[x] for x in grid)
    assert t % divisor == 0 and t % (7*divisor) != 0
print("57 projective lines, 35 alternatives, two inverse trace obstructions passed")

A = [(i,) for i in (0, 1, 2, 4)]
R = {(i, 0) for i in Z} | {(0, i) for i in Z} | {(i, i) for i in (1, 2, 4)}
rectangle = [x+y for x, y in product(A, repeat=2)]
assert len(R) == 16 and counts(R) == counts(rectangle)
assert all(len(set(coord)) == 7 for coord in zip(*R))


def lift(code):
    return [(x, 2*x % 7, y, 2*y % 7) for x, y in code]


assert counts(lift(R)) == counts(lift(rectangle))
assert all(separated(x, y) for C in (R, rectangle) for x, y in combinations(lift(C), 2))
assert all(367 % p for p in range(2, 20)) and 367 % 7 == 3
print("Nonproduct homometric counterexample and separated lift passed")

# Only the 98-word prefix is needed. The suffix proof uses paired_inputs.py.
words = {(a, b, e): (a, b, (a+b+e) % 7,
                     (a-b+(1-e if a == b == 1 else e)) % 7)
         for a, b, e in product(Z, Z, (0, 1))}
color = {(a, b, e): (a+2*b-3*e) % 7 for a, b, e in words}
assert all(color[x] != color[y] or separated(words[x], words[y])
           for x, y in combinations(words, 2))
readings = list(product((0, 1), (2, 3)))
for i, j in readings:
    assert Counter((x[i], x[j]) for x in words.values()) == Counter({z: 2 for z in product(Z, repeat=2)})
cycle = [(0, 2, 1), (0, 3, 0), (0, 4, 1), (0, 5, 0), (0, 6, 1),
         (0, 0, 0), (0, 1, 1), (1, 1, 1), (1, 2, 0)]
assert len(set(cycle)) == 9
for x, y in zip(cycle, cycle[1:]+cycle[:1]):
    assert any(all(words[x][k] == words[y][k] for k in read) for read in readings)
print("Double cover, all four readings, color separation and odd cycle passed")


def volume(code):
    return len({tuple((x+y) % 7 for x, y in zip(w, s))
                for w in code for s in product((-1, 0, 1), repeat=len(w))})


assert (volume(lift(R)), volume(lift(rectangle))) == (1008, 1024)
print("Same full pair data. Ternary neighborhood volumes 1008 and 1024.")
