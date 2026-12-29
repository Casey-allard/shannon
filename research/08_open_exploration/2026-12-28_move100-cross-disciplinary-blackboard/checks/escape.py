"""Verify deletable clique covers for the Ocean seed. Input as in phase_lift."""

from collections import Counter, defaultdict
from itertools import combinations

from phase_lift import W, box

words = sorted(W)
cells = defaultdict(set)
for i, x in enumerate(words):
    for z in box(x):
        cells[z].add(i)


def touch(x, cells):
    return set().union(*(cells[z] for z in box(x)))


classes = [{x} for x in words]
for x in range(7**5):
    seen = touch(x, cells)
    if len(seen) == 1:
        classes[next(iter(seen))].add(x)
assert Counter(map(len, classes)) == {1: 357, 2: 10}
library = set().union(*classes)
for i, V in enumerate(classes):
    assert all(touch(x, cells) == {i} for x in V)
switch = sorted(library - W)


def adjacent(x, y):
    return not box(x).isdisjoint(box(y))


edges = [(x, y) for x, y in combinations(switch, 2) if adjacent(x, y)]
assert sorted(x for e in edges for x in e) == switch
assert all(
    sum((x // 7**j - y // 7**j) % 7 != 0 for j in range(5)) == 2
    for x in switch
    for y in [words[next(iter(touch(x, cells)))]]
)
print("PASS five disjoint switches", edges)

occupied = defaultdict(set)
for x in library:
    for z in box(x):
        occupied[z].add(x)
by_mask = defaultdict(list)
hist = Counter()
for x in set(range(7**5)) - library:
    N = touch(x, occupied)
    m = sum(1 << i for i in touch(x, cells) if classes[i] <= N)
    k = m.bit_count()
    assert k >= 2
    hist[k] += 1
    if k <= 4:
        by_mask[m].append(x)
print("guaranteed contacts", sorted(hist.items()))


def bits(m):
    while m:
        yield m & -m
        m &= m - 1


def subsets(m):
    t = m
    while t:
        yield t
        t = (t - 1) & m


# Generate all connected unions by appending an intersecting edge.
# A strict extension of a nonsingleton using at most four labels can
# only add a two- or three-element edge.
extensions = defaultdict(set)
for m in by_mask:
    if m.bit_count() < 4:
        for b in bits(m):
            extensions[b].add(m)
unions = set(by_mask)
for k in (2, 3):
    for m in list(unions):
        if m.bit_count() == k:
            for b in bits(m):
                unions.update(m | a for a in extensions[b] if (m | a).bit_count() <= 4)

# Precompute compatibility for the actual candidates.
boxes = {x: box(x) for V in by_mask.values() for x in V}


def cover(m, skip):
    items = sorted((a & ~skip, x) for a in subsets(m) for x in by_mask.get(a, ()))
    groups = defaultdict(list)

    def fill(i):
        if i == len(items):
            return True
        opts, x = items[i]
        for j in bits(opts):
            if all(not boxes[x].isdisjoint(boxes[y]) for y in groups[j]):
                groups[j].append(x)
                if fill(i + 1):
                    return True
                groups[j].pop()
        return False

    assert fill(0)
    assert all(any(x in groups[b] for b in bits(opts)) for opts, x in items)
    assert all(
        not boxes[x].isdisjoint(boxes[y])
        for V in groups.values()
        for x, y in combinations(V, 2)
    )


for m in sorted(unions):
    for b in bits(m):
        cover(m, b)
print(
    "PASS", Counter(m.bit_count() for m in unions), sum(m.bit_count() for m in unions)
)

assert Counter(m.bit_count() for m in unions) == {2: 310, 3: 2360, 4: 15590}
