"""Verify the best single reversal window over all local seed choices."""

import json
import sys
from collections import deque
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")

raw = Path(sys.argv[1]).read_bytes()
assert (
    sha256(raw).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
seed = json.loads(raw)["seed"]
W = set().union(*(seed[a] for a in "NAD"))


def rotate(x):
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


def hood(x):
    values = [0]
    for p in (1, 7, 49, 343, 2401):
        values = [v + p * ((x // p + i) % 7) for v in values for i in (-1, 0, 1)]
    return set(values)


X = [W]
for _ in range(3):
    X.append(set(map(rotate, X[-1])))
assert set(map(rotate, X[-1])) == W
J = {x for x in range(7**5) if x not in W and len(hood(x) & W) == 1}
N = {x: hood(x) for x in set.union(J, *X)}
edges = [(x, max(J & N[x])) for x in sorted(J) if x == min(J & N[x])]
assert len(J) == 10 and set(map(rotate, J)) == J
assert len(edges) == 5 and all(len(N[x] & J) == 2 for x in J)
fixed = []
for s in X:
    assert len(s) == 367 and all(N[x] & s == {x} for x in s)
    assert all(len(N[x] & s) == 1 for x in J)
    fixed.append({x for x in s if not N[x] & J})
    assert len(fixed[-1]) == 357


def variants(i, h):
    choices = [fixed[i] & h]
    for p, q in edges:
        a, b = [next(iter(N[x] & X[i])) for x in (p, q)]
        options = {frozenset(h & pair) for pair in [{a, b}, {p, b}, {a, q}]}
        choices = [v | w for v in choices for w in options]
    return choices


possible = [set() for _ in range(3)]
for x in range(7**5):
    h = hood(x)
    for i in range(3):
        if any(N[y] & h & fixed[i] for y in h & fixed[0]):
            continue
        if any(
            not any(N[y] & b for y in a)
            for a, b in product(variants(0, h), variants(i, h))
        ):
            possible[i].add(x)

A, B = X[:2]
C, D = fixed[:2]
assert not possible[0] and not possible[2]
assert possible[1] == J | (A - C) | (B - D)
assert len(A & B) == 32 and A & B <= C & D
for left, right in [(A - C, D), (B - D, C)]:
    for n in range(1, 11):
        assert all(
            len(set.union(*(N[x] & right for x in xs))) >= n + 4
            for xs in combinations(left, n)
        )

# A fixed matching plus disjoint alternating paths for optional endpoints.
M = {}


def augment(x, seen):
    for y in sorted(N[x] & D):
        if y in seen:
            continue
        seen.add(y)
        if y not in M or augment(M[y], seen):
            M[y] = x
            return True
    return False


for x in sorted(C):
    assert augment(x, set())
assert set(M) == D and set(M.values()) == C and all(y in N[M[y]] for y in D)
used = set()
for j in sorted(J):
    a, b = [next(iter(N[j] & s)) for s in (A, B)]
    queue = deque([(a, [])])
    seen = set(used)
    while queue:
        u, path = queue.popleft()
        if b in N[u]:
            break
        for y in sorted((N[u] & D) - seen):
            queue.append((M[y], path + [y]))
            seen.add(y)
    else:
        raise AssertionError(j)
    assert not used.intersection(path) and len(set(path)) == len(path)
    assert all(y in N[x] for x, y in zip([a] + [M[v] for v in path], path + [b]))
    used.update(path)
print("Verified local neighborhoods, expansion and simultaneous matching")


def check(m, a, b, k):
    scale = 10**6
    r = scale * m + 452343
    x = (m - a) * scale
    y = (m - b) * scale
    prev = 1
    cur = r - (a + b) * scale
    yp = rp = 1
    g = 0
    while cur < x * prev:
        assert cur > 0
        g = x * g + rp
        yp, rp = yp * y, rp * r
        prev, cur = (
            cur,
            x * cur + (r - x) * rp - (a + b) * scale * yp - (k * scale) ** 2 * g,
        )
    assert cur > 0


count = 0
for m in range(330, 368):
    for a in range(1, m // 2 + 1):
        for b in range(a, m - a + 1):
            k = min(a, max(min(5, m - 330), min(10, (a + b - 4) // 2)))
            if (m, a, b) == (335, 5, 5):
                k = 4
            check(m, a, b, k)
            count += 1
print(count, "triples checked apart from the winning neutral count")


def mass_diff(r, n):
    x = 330 * 10**6
    z = 5 * 10**6
    return (
        2 * n * z * x ** (n - 1)
        + z * z * sum((j - 1) * x ** (j - 2) * r ** (n - j) for j in range(2, n + 1))
        - r**n
    )


lo = 335452343
assert mass_diff(lo, 111) < 0 < mass_diff(lo, 112) and mass_diff(lo, 113) < 0
assert mass_diff(lo + 1, 112) < 0
print("PASS unique maximizing counts and window")
