"""Exact F_7 parity-matrix certificate for intersection dimension at most two.

For a symmetric set S containing zero, P(S) is the best price of a seed
whose invertible image lies in S. The merge to check is

    P((S + T) intersect K) >= P(S) + P(T) + 5 dim(V_S intersect V_T)

for S intersect T = {0} and all interfaces of dimension at most two.
Run with python3 -B -W error. Only integer and finite-set operations are used.
"""
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


# As in frontier.py: bit zero is the origin; the other 24 bits stand for
# opposite nonzero pairs. Prices here are for a monotone lower envelope,
# not the path potentials from that file.
F = range(7)
NONZERO = range(1, 7)
points = [(0, j) for j in range(4)] + list(product(range(1, 4), F))
point_bit = {((a*x) % 7, (a*y) % 7): 1 << i
             for i, (x, y) in enumerate(points) for a in (1, -1)}
assert len(point_bit) == 49
FULL = (1 << 25) - 1
VERTICAL = (1 << 4) - 1
SCALAR = (-5, -3, -2, 0)  # Cardinalities 1,3,5,7. In dimension zero use 0.

SEEDS = {
    33554431: 0,
    262143: -2,
    2047: -3,
    16335: -4, 16127: -4, 64759: -4, 309231: -4, 65495: -4,
    325559: -4, 358383: -4, 819191: -4, 65463: -4, 65531: -4,
    15: -5, 503: -5, 7111: -5, 16093: -5, 16075: -5, 32231: -5,
    115: -6, 3013: -6,
    7: -7, 51: -7,
    3: -8,
    1: -10,
}
assert len(SEEDS) == 25
assert all(0 < s <= FULL and s & 1 for s in SEEDS)


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def chart(a, b, c, d):
    return tuple(point_bit[(a*x+b*y) % 7, (c*x+d*y) % 7] for x, y in points)


def image(s, linear):
    # Only invoked for invertible maps, hence distinct bits.
    return sum(linear[i] for i in bits(s))


# Quotient GL(2,7) by simultaneous sign, which acts trivially on every mask.
GL = {chart(a, b, c, d) for a, b, c, d in product(F, repeat=4) if (a*d-b*c) % 7}
assert len(GL) == 1008
assert all(len(set(linear)) == 25 and linear[0] == 1 for linear in GL)
orbits = {s: {image(s, linear) for linear in GL} for s in SEEDS}
assert all(s == min(orbit) for s, orbit in orbits.items())

# One bit per oriented seed. To test P(S) >= p, retain only eligible seeds
# avoiding every absent point of S. By monotonicity, it suffices to verify
# each merge on oriented seeds, since shrinking cannot destroy disjointness.
oriented = [(u, SEEDS[s]) for s, orbit in orbits.items() for u in orbit]
eligible = {p: sum(1 << i for i, (_, v) in enumerate(oriented) if v >= p)
            for p in range(-10, 11)}
avoids = [sum(1 << i for i, (s, _) in enumerate(oriented) if not s & (1 << j))
          for j in range(25)]


@lru_cache(None)
def at_least(s, price):
    assert 0 < s <= FULL and s & 1
    if price <= -10:
        return True
    candidates = eligible[price]
    for j in bits(FULL ^ s):
        candidates &= avoids[j]
    return bool(candidates)


def exact(s, price):
    return at_least(s, price) and not at_least(s, price + 1)


assert all(exact(s, p) for s, p in SEEDS.items())
assert exact(FULL, 0)


def scalar(a):
    # One representative of each symmetric line set up to nonzero scaling.
    return {x for x in F if min(x, 7-x) <= a}


def rectangle(a, b):
    return sum(1 << i for i, (x, y) in enumerate(points) if x in a and y in b)


# Padding a 0- or 1-dimensional ambient space with independent, unrestricted
# axes preserves price. Pad the two merge inputs using distinct new axes;
# this preserves their intersection and the sum restricted to the old K.
# A leaf with nonzero column has price -3 on its line or 0 at a zero cut.
assert SCALAR[1] == -3 and SCALAR[3] == 0
for i, j in product(range(4), repeat=2):
    assert exact(rectangle(scalar(i), scalar(j)), SCALAR[i] + SCALAR[j])


# All pullbacks have at least the old price. In rank one the preimage is
# a line section times a full line. Rank zero gives the entire plane.
# Invertible maps preserve price by definition. A restriction to a smaller
# K is covered by padding its domain and using a map onto K, so below it
# suffices to test the whole sum or a 2-plane containing K.
singular = [chart(a, b, c, d) for a, b, c, d in product(F, repeat=4)
            if not (a*d-b*c) % 7]
assert len(singular) == 385
for s, price in SEEDS.items():
    for linear in singular:
        preimage = sum(1 << i for i, b in enumerate(linear) if b & s)
        assert at_least(preimage, price)
    # Also check splitting into a line section and a scalar projection.
    for a, b in points[1:]:
        values = [(a*points[i][0]+b*points[i][1]) % 7 for i in bits(s)]
        section = values.count(0) - 1
        projection = len({min(v, 7-v) for v in values}) - 1
        assert price <= SCALAR[section] + SCALAR[projection]

print("25 seeds,", len(oriented), "oriented masks; padding and pullbacks OK")


# Intersection dimension zero: in a direct sum the interface is the
# intersection of the two pullbacks. Intersection dimension two: take the
# ordinary sum in the common plane if the two masks meet only at zero.
# In either case one global change of basis fixes the first seed.
pair_sums = [[point_bit[(x+u) % 7, (y+v) % 7] |
              point_bit[(x-u) % 7, (y-v) % 7] for u, v in points]
             for x, y in points]


def plane_sum(s, t):
    out = 0
    for i in bits(s):
        for j in bits(t):
            out |= pair_sums[i][j]
    return out


direct_count = 0
for s, p in SEEDS.items():
    for t, q in oriented:
        assert at_least(s & t, p+q)
        if s & t == 1:
            assert at_least(plane_sum(s, t), p+q+10)
            direct_count += 1
print("Intersection dimension 0 and 2 OK;", direct_count, "disjoint sums")


# Intersection dimension one. Write the inputs as (x,z), (y,w) with the
# common line vertical; their sum is (x,y,z+w). Every plane section reduces
# to one of three forms under vertical shears, scalings and exchange.
#
# 0. If the coefficient of z+w is nonzero, absorb both other terms by
#    shears and negate w. Test existence of a common z for (x,z),(y,z).
# 1. If the relation uses both x and y only, rescale so x=y. At each x
#    add the two vertical fibers.
# 2. Otherwise set x=0 (or exchange inputs). Add the section at 0 of
#    the first seed to every vertical fiber of the second.


def representatives(orbit, maps):
    left = orbit.copy()
    reps = []
    while left:
        v = left.pop()
        reps.append(v)
        left.difference_update(image(v, g) for g in maps)
    return reps


# In 0 the two horizontal scales are free and the vertical scale is
# common. In 1 both scales are common, but shears are independent:
# the output is merely sheared by the sum of the two shears. The same
# reduction is valid in 2; the first shear vanishes on x=0.
groups = (
    [chart(a, 0, 0, b) for a, b in product(NONZERO, repeat=2)],
    [chart(a, 0, 0, 1) for a in NONZERO],
    [chart(a, 0, c, b) for a, b, c in product(NONZERO, NONZERO, F)],
    [chart(1, 0, c, 1) for c in F],
)
reps = [{s: representatives(orbit, group) for s, orbit in orbits.items()}
        for group in groups]


@lru_cache(None)
def fibers(s):
    return tuple(sum(1 << y for y in F if s & point_bit[x, y]) for x in F)


add = [[sum(1 << k for k in {(a+b) % 7 for a in bits(i) for b in bits(j)})
        for j in range(128)] for i in range(128)]


@lru_cache(None)
def flatten(rows):
    # Representatives use x=0,1,2,3 only.
    return sum(1 << j for j, (x, y) in enumerate(points) if rows[x] & (1 << y))


def section(s, t, case):
    a, b = fibers(s), fibers(t)
    if case == 0:
        return sum(1 << j for j, (x, y) in enumerate(points) if a[x] & b[y])
    if case == 1:
        return flatten(tuple(add[a[x]][b[x]] for x in range(4)))
    return flatten(tuple(add[a[0]][b[x]] for x in range(4)))


counts = [0, 0, 0]
for case in range(3):
    first, second = reps[:2] if case == 0 else reps[2:]
    for s, p in SEEDS.items():
        for t, q in SEEDS.items():
            # Exchanging inputs in case 0 just exchanges output axes.
            # In case 1 it leaves the output unchanged. Case 2 is ordered.
            if case != 2 and s > t:
                continue
            if p+q+5 <= -10:
                continue  # the origin seed suffices
            for u in first[s]:
                for v in second[t]:
                    if u & v & VERTICAL != 1:
                        continue
                    out = section(u, v, case)
                    assert at_least(out, p+q+5), (case, u, v, p, q, out)
                    counts[case] += 1
assert counts == [240888, 39461, 67627]
print("Intersection dimension 1 OK; composition, fiber sum, section sum:", counts)
