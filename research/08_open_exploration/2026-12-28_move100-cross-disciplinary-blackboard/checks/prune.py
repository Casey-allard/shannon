"""Envelope for every size and split of the six REUSE subtrees."""

import runpy
from itertools import pairwise, product
from math import prod
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
root = Path(__file__).parent
R = runpy.run_path(str(root / "reuse.py"))
G = runpy.run_path(str(root / "scale.py"))
D = G["D"]
T = 100000
points = [
    (0, T),
    (14091, 84332),
    (30340, 64626),
    (39724, 51453),
    (45059, 41924),
    (47731, 34649),
    (48440, 29543),
    (50000, 25000),
]
# Last pair is the average of the four edge cliques other than 23.
for n in range(1, 116):
    u, v, d = T * n * D, T * 66 * D, 66 * G["y"][n]
    assert any(
        i * d <= u <= j * d and (j - i) * (v - k * d) <= (l - k) * (u - i * d)
        for (i, k), (j, l) in pairwise(points)
    )
edges = [tuple(T * int((j - i) % 5 < 2) for j in range(5)) for i in range(5)]
assert tuple(
    sum(e[j] for i, e in enumerate(edges) if i != 2) // 4 for j in range(5)
) == (50000, 50000, 25000, 25000, 50000)
S = edges + [(x, x, h, h, x) for x, h in points[1:-1]]


def join(a, b):
    return tuple(sum(a[int(i)] * b[int(j)] for i, j in r.split()) for r in R["rules"])


rot = R["rot"]
# Last interval either stops with a clique or uses the rotated join.
tails = [(e, T) for e in edges]
for e, f in product(S, repeat=2):
    a = rot(e, 3)
    d = T * T - a[0] * f[0]
    z = rot(join(a, f), 3)
    if d == 0:
        assert not any(z)
    else:
        tails.append((z, d))
count = 0
for a, b, c, d in product(S, repeat=4):
    slots = [a, b, c, rot(d, 2)]
    w = [0] * 6
    for row in R["patterns"]:
        w[5 if row[-1] == "*" else int(row[-1])] += prod(
            T if s == "*" else x[int(s)] for s, x in zip(row[:4], slots, strict=True)
        )
    u, v, r, s, t, total = w
    gap = T**4 - total
    for (p, q, i, j, k), y in tails:
        assert u * p + v * q + r * i + s * j + t * k <= gap * y
        count += 1
print("PASS", count, "outer menu comparisons")
