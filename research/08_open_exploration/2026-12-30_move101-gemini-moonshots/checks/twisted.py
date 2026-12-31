"""Integer certificates for the geometry session's twisted state graph."""
from itertools import combinations, product

if not __debug__:
    raise ValueError("Assertions required")

vertices = list(product(range(7), repeat=2))


def adjacent(p, q):
    (i, x), (j, y) = sorted((p, q))
    if (i, j) == (0, 6):
        return (x - 2 * y) % 7 in (0, 1, 6)
    return p != q and j - i <= 1 and (x - y) % 7 in (0, 1, 6)


edges = {p: {q for q in vertices if adjacent(p, q)} for p in vertices}
assert {len(a) for a in edges.values()} == {8}
witness = [(i, int(a)) for i, row in enumerate("35 0 35 1 46 2 04".split()) for a in row]
assert len(witness) == 11 and not any(adjacent(*p) for p in combinations(witness, 2))

# Maximize by recording the first and most recent occupied subsets.
rows = [frozenset(x for x in range(7) if b >> x & 1) for b in range(128)]
rows = [s for s in rows if all((x + 1) % 7 not in s for x in s)]


def ok(a, b, twist=1):
    return all((twist*x-y) % 7 not in (0, 1, 6) for x, y in product(a, b))


values = {(s, s): len(s) for s in rows}
for _ in range(6):
    extended = {}
    for (first, last), size in values.items():
        for nxt in rows:
            if ok(last, nxt):
                key = first, nxt
                extended[key] = max(extended.get(key, 0), size + len(nxt))
    values = extended
assert max(v for (i, j), v in values.items() if ok(j, i, 2)) == 11
assert max(v for (i, j), v in values.items() if ok(j, i)) == 10

# Fractional cover and independent dual check, both scaled by six.
cover = {p: 0 for p in vertices}
total = 0
for i, x in vertices:
    clique = ([(6, x), (6, (x+1)%7), (0, (2*x+1)%7)] if i == 6
              else list(product((i, i+1), (x, (x+1)%7))))
    assert all(adjacent(*pair) for pair in combinations(clique, 2))
    total += 2 - i % 2
    for p in clique:
        cover[p] += 2 - i % 2
assert set(cover.values()) == {6} and total == 77


def check(remaining, cost):
    assert cost <= 6
    while remaining:
        p = remaining.pop()
        check(remaining & edges[p], cost + 2 - p[0] % 2)


check(set(vertices), 0)
assert sum(2 - i % 2 for i, _ in vertices) == 77
print("alpha 11, fractional clique cover 77/6, untwisted alpha 10")
