"""Signed phase lines. IDs 0..6 have positive slope, 7..13 negative."""
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations

R = tuple(range(7))
P = [
    p for p in permutations(R) if all((x - y) % 7 in (0, 1, 6) for x, y in enumerate(p))
]


def points(a, p):
    return tuple((x, ((1 if a < 7 else -1) * x + a) % 7) for x in p)


@cache
def compatible(a, p, b, q):
    A, B = points(a, p), points(b, q)
    return all(
        (x - u) % 7 in (0, 1, 6) and (y - v) % 7 not in (1, 6)
        for (x, y), (u, v) in zip(A, B)
    )


def solve(lines, done=((0, R),)):
    if not lines:
        return done
    a, *t = lines
    for p in P:
        if all(compatible(a, p, b, q) for b, q in done):
            s = solve(t, done + ((a, p),))
            if s:
                return s


# Rotate u and y so that two opposite lines meet at (0,0).
# Reflect y so the minority sign is negative.
exceptional = set()
for m in (1, 2):
    for s in combinations(range(1, 7), 3 - m):
        for b in combinations(range(8, 14), m - 1):
            ls = (0, 7) + s + b
            covered = [
                i
                for i in R
                if len(
                    {y for a in ls for x, y in points(a, R) if (x - i) % 7 in (0, 1)}
                )
                == 7
            ]
            if not covered:
                continue
            solution = solve(ls[1:])
            if solution:
                cliques = list(zip(*(points(a, p) for a, p in solution), strict=True))
                assert all(
                    all(
                        (u - x) % 7 in (0, 1, 6) and (v - y) % 7 not in (1, 6)
                        for (u, v), (x, y) in combinations(C, 2)
                    )
                    for C in cliques
                )
                assert set().union(*map(set, cliques)) == {
                    z for a in ls for z in points(a, R)
                }
                continue
            assert len(covered) == 1
            gaps = sorted(
                min((a - b) % 7, (b - a) % 7)
                for a, b in combinations(ls, 2)
                if a // 7 == b // 7
            )
            assert gaps == ([1, 2, 3] if m == 1 else [1, 2])
            exceptional.add(frozenset(ls))
assert len(exceptional) == 14
print("PASS", len(exceptional), "normalized exceptions")
# Four corners and their shared pivots, written as (prefix, u, y).
corners = [(0, 0), (2, 0), (2, 2), (0, 2)]
mid = [(1, 0), (2, 1), (1, 2), (0, 1)]
pivots = [0, 3, 4, 1]
lines = [0, 7, 1, 9]
assert frozenset(lines) in exceptional
assert sum((-1) ** i * u for i, u in enumerate(pivots)) % 7 == 0
family = set()
for i, a in enumerate(lines):
    group = set()
    for u, y in points(a, R):
        x = (
            mid[i]
            if u == pivots[i]
            else mid[i - 1]
            if u == pivots[i - 1]
            else corners[i]
        )
        group.add((x, u, y))
    assert len(group) == 7
    family.update(group)
assert len(family) == 24


def apart(x, y):
    return any((i - j) % 7 in (2, 3, 4, 5) for i, j in zip(x, y, strict=True))


for (x, u, v), (y, w, z) in combinations(family, 2):
    assert apart(x + (u,), y + (w,)) or (v - z) % 7 in (1, 6)
assert all(
    any(not apart(a, b) for a, b in combinations(S, 2))
    for S in combinations(corners + mid, 5)
)
assert all(apart(a, b) for a, b in combinations(corners, 2))
print("PASS four flips, 24 separated assignments versus 28")

t = Fraction(3258858884, 10**9)
assert 371 - 99 * (Fraction(1, 2) - t / 7) > t**5 > 371 - 100 * (Fraction(1, 2) - t / 7)
