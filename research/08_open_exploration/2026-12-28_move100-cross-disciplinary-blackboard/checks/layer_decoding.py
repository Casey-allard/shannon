"""Check bin decoding directly on physical tuples."""
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("enable assertions")


def edge(x, y):
    return all((a-b) % 7 in (6, 0, 1) for a, b in zip(x, y, strict=True))


def check(words):
    assert all(not edge(x, y) for x, y in combinations(words, 2))


def verify(bins):
    for i in range(2):
        check([x for b in bins for x in b[i]])
    # Each nontrivial bin of these examples is a complete rectangle.
    for a, b in bins:
        assert all(edge(x, y) for x in a for y in b)
        for c, d in bins:
            if any(edge(x, y) for x in a for y in d):
                assert len(a)*len(d) <= len(b)*len(c)
    patterns = list(product(range(2), repeat=2))
    values = []
    for mask in range(1, 16):
        family = [u for j, u in enumerate(patterns) if mask >> j & 1]
        selected = []
        for bins2 in product(bins, repeat=2):
            def weight(u):
                return prod(len(b[i]) for b, i in zip(bins2, u))
            winner = max(family, key=weight)
            selected.extend(x+y for x, y in product(bins2[0][winner[0]],
                                                   bins2[1][winner[1]]))
        check(selected)
        values.append(len(selected))
    print("two-block sizes by pattern mask", values)
    return values[-1]


def line(xs, slope):
    return [(x, slope*x % 7) for x in xs]


pairs = [([0], [0]), ([1, 2], [1]), ([5, 6], [6]),
         ([3], [2, 4]), ([4], [3, 5])]
bins = [(line(a, 2), line(b, 3)) for a, b in pairs]
assert sum(edge(x, y) for x in line(range(7), 2)
           for y in line(range(7), 3)) == 9
assert verify(bins) == 81
steps = (1, 1, -1, -1, 0)
walk = [tuple(sum(steps[(j-k) % 5] for j in range(i)) % 7
              for k in range(3)) for i in range(5)]
assert all(edge(walk[i], walk[j]) == ((i-j) % 5 in (0, 1, 4))
           for i, j in product(range(5), repeat=2))
copies = [[(a,)+x for x in walk] for a in (0, 2, 4)]
layers = [[] for _ in range(3)]
for j, copy in enumerate(copies):
    for x, k in zip(copy, [0, 1, 0, 1, 2]):
        layers[(k+j) % 3].append(x)
for layer in layers:
    assert len(layer) == 5
    check(layer)
square = [a[i]+b[2*i % 5] for a, b in product(copies, repeat=2)
          for i in range(5)]
check(square)
assert len(square) == 45 > 6**2
print("three layers", list(map(len, layers)), "square", len(square))
# Strict likelihood inequality and isolates. Encode every forbidden
# pair by its own coordinate with symbols 0 and 2, all others 1.
allowed = {(0, 4), (0, 5), (0, 6), (1, 6), (2, 6)}
missing = set(combinations(range(8), 2)) - allowed
v = [tuple(0 if i == a else 2 if i == b else 1 for a, b in missing)
     for i in range(8)]
assert verify([(v[:1], v[4:6]), (v[1:3], v[6:7]),
               (v[3:4], []), ([], v[7:])]) == 36
