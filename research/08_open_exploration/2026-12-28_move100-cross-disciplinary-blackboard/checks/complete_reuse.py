"""Physical saturation, run like ocean_cover.py with the same atoms.json."""

import runpy
from collections import Counter
from itertools import product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
root = Path(__file__).parent
G = runpy.run_path(str(root / "ocean_cover.py"))
R = runpy.run_path(str(root / "reuse.py"))
common = G["outputs"](G["common"])


def masks(text):
    return {frozenset(map(int, s)) for s in text.split()}


def minimal(values):
    return {a for a in values if not any(b < a for b in values)}


p = masks("014 012 23 034")
leaf = Counter()
for x in range(7**5):
    b = G["box"](x)
    if not b & common:
        leaf[frozenset(i for i, c in enumerate(G["cells"]) if c & b)] += 1
assert minimal(leaf) == p
assert sum(leaf.values()) == 9271


def join(a, b, terminal):
    values = masks(terminal)
    for l, h in product(a, b):
        if 0 in l and 0 in h:
            continue
        values.add(
            frozenset(
                i
                for i, r in enumerate(R["rules"])
                if any(int(x) in l and int(y) in h for x, y in r.split())
            )
        )
    return minimal(values)


def rot(a, j):
    return {frozenset((x - j) % 5 for x in m) for m in a}


assert join(p, p, "23") == p
last = rot(join(rot(p, 3), p, "40"), 3)
assert last == masks("034 014 234 12")
counts = Counter()
for t in product(p, p, p, rot(p, 2), last):
    n = sum(
        all(x == "*" or int(x) in u for x, u in zip(row, t, strict=True))
        for row in R["patterns"]
    )
    assert n > 0
    counts[n] += 1
print(
    "PASS physical contacts",
    sum(leaf.values()),
    "outer cases",
    sum(counts.values()),
    dict(sorted(counts.items())),
)
