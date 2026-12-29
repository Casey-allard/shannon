"""Verify the neutral reference cover and the saturation alternatives."""

import json
import sys
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
data = Path(sys.argv[1]).read_bytes()
assert (
    sha256(data).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
seed = {k: set(v) for k, v in json.loads(data)["seed"].items()}
N, B = seed["N"], seed["B"]
W = N | seed["A"] | seed["D"]
alphabet = set(range(7**5))


def shifts(x, steps):
    return {
        sum(t)
        for t in product(
            *[[(x // p + d) % 7 * p for d in steps] for p in (1, 7, 49, 343, 2401)]
        )
    }


def hood(x):
    return shifts(x, (-1, 0, 1))


assert len(N) == 322 and len(W) == 367
assert all(hood(x) & W == {x} for x in W)
count = [0] * 7**5
for x in N:
    for y in hood(x):
        count[y] += 1
small = {i for i, n in enumerate(count) if n <= 2}
assert len(small) == 1743 and W <= small
lines = (
    (Path(__file__).resolve().parents[1] / "data/neutral367.txt")
    .read_text()
    .splitlines()
)
assert lines[0] == "2"
weight = dict(tuple(map(int, line.split())) for line in lines[1:])
assert len(weight) == len(lines) - 1 == 479 and weight.keys() <= alphabet
assert min(weight.values()) > 0 and sum(weight.values()) == 734
price = [0] * 7**5
for y, w in weight.items():
    for x in shifts(y, (-1, 0)):
        price[x] += w
paid = {x for x in alphabet if price[x] >= 2}
assert small <= paid and len(paid) == 8612
assert (
    sum(
        all(x + j * p in small for j in range(7))
        for x in small
        for p in (1, 7, 49, 343, 2401)
        if x // p % 7 == 0
    )
    == 29
)
t = Fraction("3.25885888402")
C = 367 + (Fraction(7, 2) ** 5 - 367) / 2000
assert t < Fraction(7, 2) and (t**5 / C) ** 5900 > 2000
assert (Fraction("3.317") ** 5 / (367 + (Fraction(7, 2) ** 5 - 367) / 20)) ** 44 > 20
print("Cover PASS", len(paid), len(small))

U = {x for x in alphabet if not count[x]}
F = U - set.union(*(hood(x) for x in B))
assert len(U) == 104 and len(F) == 16


def maxima(V, cells):
    # Every maximum must select exactly one input per cell.
    groups = [shifts(y, (-1, 0)) & V for y in cells]
    assert set.union(*groups) == V
    groups.sort(key=len)
    near = {x: hood(x) & V for x in V}

    def visit(j, selected, allowed):
        if j == len(groups):
            yield selected
            return
        for x in groups[j] & allowed:
            yield from visit(j + 1, selected | {x}, allowed - near[x])

    return list(visit(0, set(), V))


large = maxima(
    U,
    [
        41,
        373,
        375,
        1307,
        1314,
        1365,
        1591,
        1652,
        1699,
        1756,
        1848,
        1988,
        1994,
        2033,
        3948,
        3961,
        4304,
        6167,
        6516,
        8904,
        10758,
        11108,
        12630,
        12670,
        12681,
        13404,
        13410,
        13457,
        13464,
        13754,
        14083,
        14680,
        14713,
        15474,
        15616,
        15758,
        15815,
        15858,
        15862,
        16121,
        16147,
        16347,
        16394,
        16471,
        16780,
    ],
)
little = maxima(F, [383, 1897, 1990, 6503, 13509, 14728, 15816, 16128])
assert len(large) == len(little) == 108
touch = [set.union(*(hood(x) for x in h)) for h in little]
solutions = []
for u in large:
    blocked = [u & c for c in touch]
    for h, d in zip(little, blocked, strict=True):
        for v, a in zip(little, blocked, strict=True):
            if a & d:
                continue
            assert a | d == u
            solutions.append((a, d, h, v))
assert len(solutions) == 2
for order in ["ADHV", "DAVH"]:
    assert tuple(seed[k] for k in order) in solutions
print("Saturation PASS", len(solutions))
