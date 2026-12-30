"""Integer checks for CLASS_LABELS.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)


def near(x, y):
    return (x-y) % 7 in (0, 1, 6)


def conflict(x, y):
    return all(map(near, x, y))


def check_class(words, n):
    assert len(words) == 7**n
    for signs in product((0, 1), repeat=n):
        assert len({tuple(w[2*i+b] for i, b in enumerate(signs))
                    for w in words}) == 7**n


# Parameterize x3, x4, t freely and solve for x1, x2.
two = [[((-x- y-3*t) % 7, (-2*x-4*y-t) % 7, x, y)
        for x, y in product(Z, repeat=2)] for t in Z]
base = [w+(t,) for t in Z for w in two[t]]
assert not any(conflict(x, y) for x, y in combinations(base, 2))
for t in Z:
    check_class(two[t], 2)
    check_class([w+((w[-1]+t) % 7,) for w in base], 3)
for s, t in combinations(Z, 2):
    # Two-pair compatibility is exactly cyclic adjacency here.
    assert any(conflict(x, y) for x in two[s] for y in two[t]) != near(s, t)
    # Three-pair conflicts require equal underlying 343 words.
    assert all(near(w[-1]+s, w[-1]+t) == near(s, t) for w in base)

seed_path = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates/witness_k5_367.json"
seed = json.loads(seed_path.read_text())['words']
assert len(seed) == 367 and all(len(x) == 5 and set(x) <= set(Z) for x in seed)
assert all(not conflict(x, y) for x, y in combinations(seed, 2))
assert 367 > 7**3
print("Two and three pairs verified. Five three-pair modules give 367 classes.")

t = Q("3.2588588840205")
for n in range(1, 6):
    threshold = t**(2*n-1)/7**(n-1)
    lo = threshold.numerator//threshold.denominator+1
    degree = t**(2*n)/7**n
    hi = 7*(degree.numerator//degree.denominator)//3
    assert (lo > hi) if n < 5 else (lo, hi) == (18, 18)
    print(n, lo, hi)
assert Q('3.273963638')**9 < 18*7**4 < Q('3.273963639')**9


def profiles(left, prefix=()):
    if len(prefix) == 6:
        yield prefix+(left,)
    else:
        for a in range(min(8, left)+1):
            yield from profiles(left-a, prefix+(a,))


def canonical(v):
    return min(tuple(v[(r+s*i) % 7] for i in Z) for r in Z for s in (-1, 1))


possible = {v for v in profiles(18)
            if all(sum(v[(i+j) % 7] for j in (0, 2, 4)) <= 8 for i in Z)}
claimed = set()
for a, b in product(Z, repeat=2):
    counts = Counter((a, (a+1) % 7, b, (b+1) % 7))
    claimed.add(tuple(2+counts[i] for i in Z))
assert possible == claimed and len(possible) == 28
reps = sorted(set(map(canonical, possible)))
assert len(reps) == 4
print("Layer sizes", reps)
assert near(1, 0) and not near(2, 0)
assert t**5 > 343
assert 7**4 < Q(343*367, 24) < 7**5
# Uniform seed fibers have exactly the same count at each history.
D = 7**5
for j in range(1, 101):
    D = 367*(D//343)
    assert D >= Q(367, 343)**j*(7**5-Q(343*367, 24))
print("History counts at depth 100:", D, "per label.")

# Conditional eleven-class target. Check output classes on abstract indices.
products = list(product(range(6), repeat=2))
products += list(product(range(6), (6, 8))) + list(product((6, 8), range(6)))
products += [(6+i, 6+2*i % 5) for i in range(5)]


def compatible(i, j):
    return i != j and (min(i, j) < 6 or (i-j) % 5 in (2, 3))


assert len(products) == 65 and 65*7**10 > t**20
assert all(any(map(compatible, a, b)) for a, b in combinations(products, 2))
assert 0 < Q("3.26678")**10/7**5-6 < Q("2.23606")
assert Q("2.23606")**2 < 5
print("Conditional pentagon template verified on abstract indices only.")
