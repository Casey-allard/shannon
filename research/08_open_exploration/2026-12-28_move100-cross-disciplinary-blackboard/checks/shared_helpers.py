"""Two centers, all overlapping one- and two-site blocks. Factor out tag symmetry."""
from itertools import combinations, product
from math import isqrt

n, r = 5, 2
centers = [(0,)*n, (2,)*n]


def separates(x, y, skip=()):
    return any(i not in skip and (a-b) % 7 in (2, 3, 4, 5)
               for i, (a,b) in enumerate(zip(x,y)))


def helpers(x):
    return [y for y in product(range(7), repeat=n)
            if sum(a != b for a,b in zip(x,y)) <= r and separates(x,y)]


pools = [helpers(x) for x in centers]
length = len(pools[0])
assert length == len(pools[1]) == 340
q = (length-1).bit_length()
p = q + isqrt(n-1) + 1
assert (p,q) == (12,9)
# Distinct sign strings separate at any different bit. Opposite banks
# are confusable on every bit. The empty-list witness overrides bit 0.
assert separates((1,), (6,))
for a in [0, 1, 6]:
    assert not separates((a,), (0,))
    assert separates((3,), (a,))
assert 2**q >= length
for x,y in product([centers[0]] + pools[0], [centers[1]] + pools[1]):
    assert separates(x,y)

tests = 0
for x,pool in zip(centers,pools):
    for k in [1,2]:
        for J in combinations(range(n), k):
            project = lambda y: tuple(y[i] for i in J)
            seen = {project(x)} | {project(y) for y in pool if not separates(x,y,J)}
            assert seen == {z for z in product(range(7),repeat=k)
                            if z == project(x) or separates(z, project(x))}
            assert len(seen) == 7**k - 3**k + 1
            tests += 1
for i in range(n):
    assert separates(*centers, skip=(i,))
print(tests, "center/block tests,", 2*2**p, "central words,", 2*length,
      "helpers,", 2**p, "empty lists per single site")
