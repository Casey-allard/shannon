"""Finite checks of private replacements, the sweep and adaptive decoding."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run without -O")


def near(x, y, q=5):
    return all((a-b) % q in (0, 1, q-1) for a, b in zip(x, y, strict=True))


a = [(2*i % 5, 4*i % 5) for i in range(5)]
lists = [[x, ((x[0]+1) % 5, x[1])] if i < 4 else [x] for i, x in enumerate(a)]
for i, options in enumerate(lists):
    for j, z in enumerate(options):
        assert [h for h, y in enumerate(a) if near(y, z)] == list(range(i, i+j+1))
labels = [sum(perm, ()) for perm in permutations(a)]
base = [sum(choices, ()) for choices in product(*lists)]
assert len(base) == 16 and len(labels) == 120
for z in base:
    assert [x for x in labels if near(z, x)] == labels[:1]
swapped = [sum(choices, ()) for choices in product(*lists[:3], lists[4], lists[3])]
assert sum(near(x, y) for x, y in product(base, swapped)) == 64
print("PASS: pentagon 120 labels, 16 private options, 64 ordered conflicts on one swap")


def replay(u, neighbors, k, ranks):
    r = set(u)
    pending = set(ranks)
    pivots = {}
    path = []
    while pending:
        for z in pending:
            if z not in pivots and len(neighbors[z] & r) <= k:
                pivots[z] = sorted(neighbors[z] & r)[ranks[z]]
        x = min(r)
        z, = [w for w in pending if pivots.get(w) == x]
        path.append(z)
        pending.remove(z)
        r -= neighbors[z]
    return tuple(path)


def histories(u, neighbors, k):
    paths = Counter()

    def visit(r, chosen, first, ranks):
        assert replay(u, neighbors, k, ranks) == chosen
        key = tuple(sorted(chosen))
        paths[key] += 1
        assert paths[key] <= k**len(key)
        if not r:
            if k == 1:
                assert len(key) == len(u)
                assert sum(all(x in neighbors[z] for x, z in zip(u, perm, strict=True))
                           for perm in permutations(key)) == 1
            return
        for z in neighbors:
            if z not in first and len(neighbors[z] & r) <= k:
                first[z] = sorted(neighbors[z] & r)
        for z in neighbors[min(r)]:
            if not neighbors[z].isdisjoint(chosen) or len(neighbors[z] & r) > k:
                continue
            visit(r-neighbors[z], chosen+(z,), first.copy(),
                  {**ranks, z: first[z].index(min(r))})

    visit(set(u), (), {}, {})
    return paths


for q, code in [(5, a), (7, list(product((0, 2), repeat=2)))]:
    words = list(product(range(q), repeat=2))
    neighbors = {x: {y for y in words if near(x, y, q)} for x in words}
    for k in (1, 2, 3):
        paths = histories(code, neighbors, k)
        print(f"PASS: C{q} square K={k}, {sum(paths.values())} prefixes, max multiplicity {max(paths.values())}")


# The two outputs are compatible, but either can be selected first.
toy = {i: {i} for i in range(5)}
for i, j in [(0, 3), (0, 4), (1, 3), (2, 4)]:
    toy[i].add(j)
    toy[j].add(i)
assert histories([0, 1, 2], toy, 2)[(3, 4)] == 2

# u = 1/(2 cos(pi/7)) solves u^3 - 2u^2 - u + 1 = 0.
# The polynomial decreases on (0,1).
upper = Fraction(555, 1000)
assert upper**3 - 2*upper**2 - upper + 1 < 0
assert 10*Fraction(8, 1000) + 2*upper**10 + Fraction(3, 1000) < Fraction(9, 100)
print("PASS: ambiguity witness and ten-power entropy estimate")

# G10 collision argument in the two cyclic parametrizations.
for swapped_axes in (False, True):
    choices = [(i, j) for i in range(5) for j in range(2) if i+j < 5]

    def point(i, j):
        return ((2*i+j) % 5, 4*i % 5) if swapped_axes else (i, (2*i+j) % 5)

    for (i, j), (h, b) in product(choices, repeat=2):
        hits = sum(i+r*j == h+r*b for r in range(2))
        if hits:
            assert near(point(i, j), point(h, b))
            assert hits == 2-(j != b)

# Exact coefficients of the pure-pair comparison as polynomials in q.
# q is cos(pi/cycle), v is the Fourier cosine. P-L divided by s has
# coefficients in increasing powers 1,v,v^2 of (q,1-q,-1).
for cycle in (5, 7):
    for gap in (0, 2, -2):
        distances = [min((gap+i-j) % cycle, (j-gap-i) % cycle)
                     for i, j in product((0, 1), repeat=2)]
        assert (distances.count(0), distances.count(1)) == (
            (2, 2) if gap == 0 else (0, 1))
for q in (Fraction(4, 5), Fraction(9, 10)):
    for v in (1, -q, 0, q):
        s = Fraction(3, 4)
        lhs = Fraction(1, 2)+q*s+s*(1-q)*v
        rhs = (1+s)/2 + s*(2*v*v-1)/2
        assert lhs-rhs == s*(1-v)*(v+q) >= 0
print("PASS: G10 one-block collisions, pure-gap counts and rational comparison controls")
