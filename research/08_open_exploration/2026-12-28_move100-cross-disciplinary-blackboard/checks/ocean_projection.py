"""Check public domination of Ocean plans with a reduced decision diagram."""

import json
import sys
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
data = Path(sys.argv[1]).read_bytes()
assert (
    sha256(data).hexdigest()
    == "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7"
)
wild, nodes, leaves, plans = json.loads(data)
seed = Path("pairpass3/strongest.json").read_bytes()
assert (
    sha256(seed).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
base = json.loads(seed)["seed"]
assert len(plans) == 4240 and all(1 <= k <= 10 for k, j, rows in plans)

leaves = {int(j): x for j, x in leaves.items()}


@cache
def box(x):
    return [
        sum(y)
        for y in product(
            *[[(x // p + t) % 7 * p for t in [0, 1]] for p in (1, 7, 49, 343, 2401)]
        )
    ]


hits = [0] * 7**5
for i, row in enumerate(leaves.values()):
    for x in row:
        for y in box(x):
            hits[y] |= 1 << i
exits = {700, 11554}
reserved = set().union(*(box(x) for x in exits))
reference = set().union(*(box(x) for a in "NAD" for x in base[a] if x not in exits))
profiles = set()
for x in range(7**5):
    if reserved.intersection(box(x)):
        continue
    assert reference.intersection(box(x))
    s = 0
    for y in box(x):
        s |= hits[y]
    profiles.add(s)
minimal = []
for s in sorted(profiles, key=int.bit_count):
    if not any((s & t) == t for t in minimal):
        minimal.append(s)
assert (len(profiles), len(minimal)) == (1704, 44)
ids = {j: i for i, j in enumerate(leaves)}


@cache
def bounds(i):
    if i == wild:
        return set(range(1, 12))
    if i in leaves:
        return {1}
    op, t = nodes[i]
    if op == "sum":
        return set.intersection(*(bounds(j) for j in t))
    if op == "filter":
        return bounds(t[0])
    if op == "product":
        return {x + y for x in bounds(t[0]) for y in bounds(t[1])}
    return {t[0]}


# Diagram nodes 0 and 1 are false and true. All variables are ordered tuples.
diagram = [None, None]


@cache
def make(k, v):
    if all(x == v[0] for x in v):
        return v[0]
    diagram.append((k, v))
    return len(diagram) - 1


@cache
def combine(a, b, u):
    # u is the absorbing truth value, 1 for union and 0 for intersection.
    if a == b:
        return a
    if a < 2:
        return a if a == u else b
    if b < 2:
        return b if b == u else a
    x, l = diagram[a]
    y, r = diagram[b]
    if x < y:
        return make(x, tuple(combine(t, b, u) for t in l))
    if y < x:
        return make(y, tuple(combine(a, t, u) for t in r))
    return make(x, tuple(combine(t, s, u) for t, s in zip(l, r, strict=True)))


@cache
def hit(i, k, o):
    assert k in bounds(i)
    if i == wild:
        return 1
    if i in leaves:
        assert k == 1
        return make((o, 0), tuple(s >> ids[i] & 1 for s in minimal))
    op, t = nodes[i]
    if op == "sum":
        z = 0
        for x in t:
            z = combine(z, hit(x, k, o), 1)
            if z == 1:
                break
        return z
    if op == "product":
        a, b = t
        (r,) = [v for v in bounds(a) if k - v in bounds(b)]
        return combine(hit(a, r, o), hit(b, k - r, o + r), 0)
    if op == "filter":
        # rows shared Boolean records which half receives a chosen child witness.
        j, h = t
        return combine(hit(j, k, o), make((o, 1, j, k, h // 2), (1 - h % 2, h % 2)), 0)
    assert op in ("call", "unturned")
    n, j, q = t
    assert n == k
    return make((o, 2, op, k, j), (1 - q, q))


for k in range(1, 11):
    count = 0
    for n, j, rows in plans:
        if n != k:
            continue
        z = 0
        for i in sorted({i for w, i in rows}):
            z = combine(z, hit(i, k, 0), 1)
            if z == 1:
                break
        assert z == 1, (k, j)
        count += 1
    print(k, count, len(diagram), flush=True)
