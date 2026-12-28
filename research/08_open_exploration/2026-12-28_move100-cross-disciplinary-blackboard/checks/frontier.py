"""Exact unrestricted-length certificate for F7 linear codes of pathwidth <= 2."""
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")

# One representative per sign pair, including zero.
points = [(0, y) for y in range(4)] + list(product(range(1, 4), range(7)))
lookup = {(s*x % 7, s*y % 7): i for i, (x, y) in enumerate(points) for s in (1, -1)}
assert len(lookup) == 49
full = (1 << len(points)) - 1


def idx(x, y):
    return lookup[x % 7, y % 7]


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length()-1
        mask ^= low


def chart(a, b, c, d):
    return tuple(1 << idx(a*x+b*y, c*x+d*y) for x, y in points)


charts = [chart(a, b, c, d) for a, b, c, d in product(range(7), repeat=4)
          if (a*d-b*c) % 7 and (a, b) < ((-a) % 7, (-b) % 7)]
assert len(set(charts)) == 1008
assert all(sum(row) == full and row[0] == 1 for row in charts)
table = {}


def canon(s):
    if s not in table:
        elems = list(bits(s))
        orbit = {sum(M[i] for i in elems) for M in charts}
        table.update(dict.fromkeys(orbit, min(orbit)))
    return table[s]


# Graph of a functional on the old plane, or line times new axis.
strips = {sum(1 << i for i, (x, y) in enumerate(points) if (a*x+b*y) % 7 in (0, 1, 6))
          for a, b in points}
lines = [[idx(a*x, b*x) for x in range(4)] for a, b in points[1:]]
tile = [sum(1 << i for i, (x, y) in enumerate(points)
            if y in (0, 1, 6) and mask >> min(x, 7-x) & 1) for mask in range(16)]
shifts = [[(1 << idx(x+a, y+b)) | (1 << idx(x-a, y-b)) for x, y in points]
          for a, b in points]
assert len(strips) == 25 and len({frozenset(line) for line in lines}) == 8


def moves(s):
    for mask in strips:
        yield s & mask, -3
    for line in lines:
        yield tile[sum(((s >> x) & 1) << i for i, x in enumerate(line))], -3
    for i in bits(full ^ s):
        t = s
        for j in bits(s):
            t |= shifts[i][j]
        yield t, 2


states = [full]
seen = {full}
graph = {}
for s in states:
    assert s & 1
    edges = {(canon(t), cost) for t, cost in moves(s)}
    graph[s] = edges
    for t, _ in edges:
        if t not in seen:
            states.append(t)
            seen.add(t)
assert len(graph) == 388 and len(table) == 296502

# Compute a potential and check all original moves against it.
value = {full: 0}
for _ in range(len(graph)):
    old = value.copy()
    for s in old:
        for t, w in graph[s]:
            if t not in value or value[t] < old[s]+w:
                value[t] = old[s]+w
    if old == value:
        break
assert set(value) == seen
assert value[full] == max(value.values()) == 0
assert min(value.values()) == value[1] == -10
for s in states:
    for t, cost in moves(s):
        assert value[canon(t)] >= value[s]+cost

# Matching five-column construction.
cols = ((1, 0), (0, 1), (1, 2), (1, 4), (3, 1))
sums = {tuple(sum(b*x for b, x in zip(word, row)) % 7 for row in zip(*cols))
        for word in product((0, 1), repeat=5)}
assert len(sums) == 32
print("Width two:", len(states), "orbits,", sum(map(len, graph.values())),
      "edges, potential [-10,0], 32 distinct binary sums")
