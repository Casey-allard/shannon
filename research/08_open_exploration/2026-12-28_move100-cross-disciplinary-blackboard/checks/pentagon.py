"""Exact pentagon packing search. No optimization library or floating point."""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product

if not __debug__:
    raise RuntimeError('Enable assertions')


def signed(row):
    row = tuple(row)
    return min(tuple(x % 7 for x in row), tuple(-x % 7 for x in row))


def bases(rows):
    for (i, (a, b)), (j, (c, d)) in permutations(enumerate(rows), 2):
        det = (a*d - b*c) % 7
        if det:
            g = pow(det, -1, 7)
            for s in (1, -1):
                yield tuple(sorted(signed(((u*d-v*c)*g, (a*v-b*u)*s*g))
                                   for k, (u, v) in enumerate(rows) if k not in (i, j)))


def types():
    rows = sorted({signed(x) for x in product(range(7), repeat=2)})
    for B in combinations_with_replacement(rows, 3):
        if any(all((u*x+v*y) % 7 in (0, 1, 6) for u, v in B)
               for x, y in [(0, 1), (1, -1), (1, 0), (1, 1)]):
            continue
        if min(bases(((1, 0), (0, 1))+B)) == B:
            yield B


points = list(product(range(7), repeat=3))
ids = {x: i for i, x in enumerate(points)}
diff = [[signed(a-b for a, b in zip(x, y)) for y in points] for x in points]
directions = [p for p in points if any(p) and next(x for x in p if x) == 1]


def errors(B):
    for x, y, *w in product((-1, 0, 1), repeat=5):
        yield x, y, tuple(i-a*x-b*y for i, (a, b) in zip(w, B))


def cliques(mask, size):
    if size == 0:
        yield ()
        return
    while mask.bit_count() >= size:
        bit = mask & -mask
        mask ^= bit
        i = bit.bit_length()-1
        for t in cliques(mask & adj[i], size-1):
            yield (i,)+t


def common(vertices):
    mask = (1 << 343)-1
    for i in vertices:
        mask &= adj[i]
    return mask


def same_period():
    # Anchor zero in the middle three. List possible outer threes on either side.
    outer = defaultdict(set)
    count = 0
    for t in cliques(adj[0], 6):
        assert not common((0,)+t)
        count += 1
        for pair in combinations(t, 2):
            outer[pair].add(tuple(i for i in t if i not in pair))

    @cache
    def threes(four):
        return list(cliques(common(four), 3))

    ends = 0
    for choices in outer.values():
        triples = {a for b in choices for a in threes(b)}
        ends += len(triples)
        masks = [sum(1 << x for x in e) for e in triples]
        for a in triples:
            forbidden = ~common(a)
            assert all(forbidden & mask for mask in masks)
    return count, ends


def different_period(B, v):
    # Mod out one more direction. The other period projects to this line.
    line = [ids[tuple(i*x % 7 for x in v)] for i in range(7)]
    regions = set()
    for t in cliques(common(line), 4):
        mask = common(t)
        assert not mask & common(line)
        regions.add(mask)
    if not regions:
        return 0
    k = v.index(1)

    def proj(p):
        return tuple((x-p[k]*v[i]) % 7 for i, x in enumerate(p) if i != k)

    fibers = defaultdict(int)
    for i, p in enumerate(points):
        fibers[proj(p)] |= 1 << i
    subsets = {frozenset(s for s, m in fibers.items() if not m & ~r) for r in regions}
    maximal = [s for s in subsets if not any(s < t for t in subsets)]
    err = [(x, y, d[k], proj(d)) for x, y, d in errors(B)]
    for a, b, c in directions:
        if not (a or b):
            continue
        syndromes = [((a*x+b*y+c*z) % 7,)+s for x, y, z, s in err]
        if syndromes.count((0, 0, 0)) != 1:
            continue
        conflicts = set(syndromes)
        for u in maximal:
            # One coset of the second packet was translated to zero.
            pool = [(i,)+s for i in range(7) for s in u if (i,)+s not in conflicts]
            for x, y in combinations(pool, 2):
                assert tuple((i-j) % 7 for i, j in zip(x, y)) in conflicts
    return 1


total = seven = ends = mixed = 0
for B in types():
    total += 1
    bad = {signed(t) for _, _, t in errors(B)}
    adj = [sum(1 << j for j, d in enumerate(row) if d not in bad) for row in diff]
    n, m = same_period()
    seven += n
    ends += m
    mixed += sum(different_period(B, v) for v in directions)
print(total, seven, ends, mixed, flush=True)
assert (total, seven, ends, mixed) == (83, 5939, 135045, 60)

profiles = [p for p in product(range(8), repeat=5) if sum(p) <= 16 and
            all(p[i]+p[i-1] <= 7 for i in range(5)) and
            (sum(p) == 16 or all(p[i]+max(p[i-1], p[(i+1) % 5]) == 7 for i in range(5)))]
assert max(sum(a[i]*b[2*i % 5] for i in range(5)) for a in profiles for b in profiles) == 53
