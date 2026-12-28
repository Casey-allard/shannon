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
assert value[15] == -6 and value[3] == -8  # axis and three-point segment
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

# G52. Verify both zero-weight cycles and the minimum-split obstruction.
def plus(s, x, y):
    assert (x % 7, y % 7) not in s
    return {((i+x*t) % 7, (j+y*t) % 7) for i, j in s for t in (-1, 0, 1)}


def splits(s):
    return {(sum((a*x+b*y) % 7 == 0 for x,y in s),
             len({(a*x+b*y) % 7 for x,y in s})) for a,b in points[1:]}


square = set(product(range(7),repeat=2))
d = (0,1,6)
s3 = plus(set(product(d,repeat=2)),2,1)
s4 = plus(s3,1,-2)
other = plus(s3,1,3)
assert plus(s4,3,3) == plus(other,3,-1) == square
assert square-s4 == set(product((3,4),repeat=2))
assert square-other == {(3,6),(4,1)}
assert splits(s3) == {(7,5),(3,7),(5,7)}
assert splits(s4) == {(7,7),(5,7)}
assert (7,5) in splits(plus({p for p in s4 if sum(p)%7 in d},3,3))
print("G52 zero-weight cycles and split obstruction verified")
