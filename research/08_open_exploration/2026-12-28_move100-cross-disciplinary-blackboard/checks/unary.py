"""Cancellation and triangle checks for a predicted ending letter."""

from fractions import Fraction

if not __debug__:
    raise RuntimeError("Assertions required")
from itertools import permutations, product
from collections import defaultdict, Counter

F = range(7)


def d(x):
    return min(x % 7, -x % 7)


def good(r, s):
    return {2, 3} <= set(map(d, (s, r + s, r - s)))


def signature(p):
    return tuple(
        tuple([(x + s * i) % 7 for i, x in enumerate(p)].count(j) for j in F)
        for s in (1, -1)
    )


def step(a, b):
    return tuple(
        tuple(y[(i - 3) % 7] + y[(i + 3) % 7] - x[i] for i in F) for x, y in zip(a, b)
    )


def canonical(p):
    return min(
        tuple(s * (p[(b + r * i) % 7] - p[b]) % 7 for i in F)
        for b, r, s in product(F, (1, -1), (1, -1))
    )


def legal(p):
    for r, s in product(F, repeat=2):
        if not good(r, s):
            bins = [0] * 7
            for a, b in product(F, repeat=2):
                bins[(p[a][b] - r * a - s * b) % 7] += 1
            if bins != [7] * 7:
                return False
    return True


P = defaultdict(list)
first = []
for p in permutations(F):
    P[signature(p)].append(p)
    if p[0] == 0 and canonical(p) == p:
        first.append(p)
count = Counter()


def visit(rows, S):
    if len(rows) == 7:
        count["latin"] += 1
        if legal(rows):
            count["valid"] += 1
            if any(
                (rows[i][j] - i * rows[1][0] - j * rows[0][1]) % 7
                for i, j in product(F, repeat=2)
            ):
                count["nonlinear"] += 1
                assert any(
                    all(
                        rows[i][j] == rows[0][(j + h * i) % 7]
                        for i, j in product(F, repeat=2)
                    )
                    for h in (3, -3)
                )
        return
    for row in P[S[len(rows)]]:
        if all(a != b for p in rows for a, b in zip(p, row)):
            visit(rows + [row], S)


for p in first:
    start = signature(p)
    for t in P:
        S = [start, t]
        while len(S) < 7:
            u = step(*S[-2:])
            if u not in P:
                break
            S.append(u)
        if len(S) == 7:
            count["paths"] += 1
            visit([p], S)

assert (len(first), len(P)) == (39, 3669)
assert count == dict(latin=1588, paths=146, valid=82, nonlinear=72)
Q = list(product(F, repeat=2))
slopes = {(r, s) for r, s in Q if good(r, s)}
assert len(slopes) == 20 and all(r and s for r, s in slopes)
assert {d(r) for r, s in slopes if d(s) == 1} == {3}


def conflict(x, y):
    a, b = d(x[0] - y[0]), d(x[1] - y[1])
    return x != y and a <= 2 and a + b <= 3


for r, s in slopes:
    neighbors = [x for x in Q if conflict(x, (0, 0)) and d(r * x[0] + s * x[1]) <= 1]
    assert any(
        conflict(x, y) and d(r * (x[0] - y[0]) + s * (x[1] - y[1])) <= 1
        for x, y in product(neighbors, repeat=2)
    )
for r in (3, -3):
    for h in F[1:]:
        # (0,0) in layer 0, two adjacent neighbors in layer h.
        neighbors = [x for x in Q if conflict(x, (0, 0)) and (r * x[0] + x[1]) % 7 == h]
        assert any(conflict(x, y) for x, y in product(neighbors, repeat=2))

# G53 example checks.
row = (0, 3, 4, 1, 5, 4, 3)
assert sorted(sum(conflict((i, row[i]), (j, row[j])) for j in F) for i in F) == [
    0,
    0,
    2,
    2,
    2,
    2,
    2,
]
for offsets, target in [((0, 3), 3), ((0, 2, 4), 4)]:
    V = [(a, (3 * a + b) % 7) for a, b in product(F, offsets)]

    def clique(V):
        return max(
            [0]
            + [
                1 + clique([y for y in V[i + 1 :] if conflict(x, y)])
                for i, x in enumerate(V)
            ]
        )

    assert clique(V) == target
    if target == 3:
        assert max(clique([x for x in V if x[0] in (0, h)]) for h in F[1:]) == 2
        triangle = [(0, 0), (1, 6), (2, 6)]
        assert clique(triangle) == 3
assert 49 < 3 * Fraction(5216, 1000) * Fraction(3317, 1000)
print("Unary cancellation", count, "and all triangle covers verified")
