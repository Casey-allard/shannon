"""Finite inputs to M99.27–30. No numerical optimization."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def near(x, y, q=7):
    return all((a-b) % q in (0, 1, q-1) for a, b in zip(x, y, strict=True))


def cube(n):
    return list(product((0, 1), repeat=n))


def face(x):
    return {tuple(a+b for a, b in zip(x, m, strict=True))
            for m in cube(len(x)) if near(tuple(a+b for a, b in zip(x, m, strict=True)), (0,)*len(x))}


def square(x):
    # One free bit per pair, following 00 -> 10 -> 11 -> 01 -> 00.
    free = {i + (x[i] != x[i+1]) for i in range(0, len(x)-1, 2)}
    return tuple(bit-2*(1-bit) + (1-2*bit)*(i in free) for i, bit in enumerate(x))


faces = {x: face(x) for x in product(range(-2, 2), repeat=3)}
for x, fx in faces.items():
    assert len(fx) == 2**sum(a in (-1, 0) for a in x)
    for y, fy in faces.items():
        assert near(x, y) == bool(fx & fy)
for n in range(1, 8):
    labels = [square(x) for x in cube(n)]
    assert all(sum(a in (-1, 0) for a in x) == n//2 for x in labels)
    assert not any(near(x, y) for x, y in combinations(labels, 2))
    for j in range(n+1):
        assert sum(comb(sum(x), j) for x in cube(n)) == comb(n, j)*2**(n-j)
for n in range(1, 5):
    for gap in product(range(-2, 3), repeat=n):
        ref = tuple(int(a in (-1, 2)) for a in gap)
        for observer in cube(n):
            diff = tuple(a-b for a, b in zip(gap, observer, strict=True))
            if min(diff) >= -2 and max(diff) <= 1:
                assert sum(a != b for a, b in zip(ref, observer, strict=True)) <= sum(
                    a in (-1, 0) for a in diff)
print("PASS: ternary faces, full cube construction, observer radius")


def type_class(x):
    return sorted(set(permutations(x)))


# Two input labels (0,2), two forward options each, one of each pair type.
pairs = type_class([(0, 0), (0, 1), (2, 2), (2, 3)])
labels = type_class([0, 0, 2, 2])
outputs = type_class([0, 1, 2, 3])
fibers = {x: [tuple(z for _, z in seq) for seq in pairs if tuple(a for a, _ in seq) == x]
          for x in labels}
assert {len(f) for f in fibers.values()} == {4}
assert Counter(z for f in fibers.values() for z in f) == Counter(outputs)
assert all(near(z, w) for f in fibers.values() for z, w in product(f, repeat=2))
assert {sum(near(z, w) for w in outputs) for z in outputs} == {5}
# Overlapping index fibers. One output now has two different explanations per type.
pairs = type_class([(0, 0), (0, 1), (1, 1), (1, 2)])
assert set(Counter(tuple(z for _, z in seq) for seq in pairs).values()) == {2}
# Individual replacements need not compose.
assert near((0,), (1,)) and near((3,), (2,))
assert not near((0,), (2,)) and not near((1,), (3,)) and near((1,), (2,))
print("PASS: equal fibers, regular output types, overlapping occurrences, single replacements")


def differences(points, q):
    return Counter(tuple((a-b) % q for a, b in zip(x, y, strict=True))
                   for x, y in product(points, repeat=2))


def nonempty(points):
    for size in range(1, len(points)+1):
        yield from combinations(points, size)


for q in (5, 7):
    for clique in nonempty(cube(3)):
        counts = differences(clique, q)
        assert sum(x*x for x in counts.values())**3 <= len(clique)**8
        assert len(counts)**3 >= len(clique)**4
    for s in nonempty([(a,) for a in range(q)]):
        r = differences(s, q)
        closed = sum(r[(a,)] for a in (0, 1, q-1))
        for c in nonempty(cube(1)):
            rc = differences(c, q)
            overlap = sum(r[v]*w for v, w in rc.items())
            assert overlap**6 <= (len(s)*closed)**3 * len(c)**8
            size = len({(x[0]+y[0]) % q for x, y in product(s, c)})
            assert size**6 * closed**3 >= len(s)**9 * len(c)**4
print("PASS: binary clique energies and differences, finite overlap and expansion")
