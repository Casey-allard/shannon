"""Universal local checks for middle-level collisions in FEED covers."""

from itertools import product

forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]


def lee(x):
    return abs((x + 3) % 7 - 3)


def values(x, y):
    return tuple((a * x + b * y + 3) % 7 - 3 for a, b in forms)


def allowed(x, y):
    return lee(x) <= 2 and lee(x) + lee(y) <= 3


def sign(x):
    assert x
    return 1 if x > 0 else -1


D = [(i, j) for i, j in product(range(7), repeat=2) if allowed(i, j)]
for x, y in D[1:]:
    v = values(x, y)
    assert abs(v[2]) > 1 or abs(v[4]) > 1
Y = values(2, 0)
assert Y == (-3, -3, -1, -1, 2)
pm = (-1, 1)
V = {}
for a in pm:
    for x, y in ((1, 2), (2, -1)):
        u = values(a * x, a * y)
        assert allowed(a * x, a * y) and all(not allowed(i * x, i * y) for i in [2, 3])
        assert abs(u[2]) == 2 and max(map(abs, u[3:])) == 1
        V[sign(u[0]), sign(u[1])] = u
assert len(V) == 4
for a, b in product(pm, repeat=2):
    assert lee(3 * a + 3 * b) <= 1
    for v in V.values():
        assert any(a * v[2] + b * z * Y[4] == 0 for z in pm)
# Either port 4 or 5 can be zeroed at the first index for each first sign.
# The partners in the first and second matchings need not coincide.
for s, i in product(pm, (3, 4)):
    (t,) = [t for t in pm if V[s, t][i] == 0]
    u = V[s, t]
    for a, b, c, d in product(pm, repeat=4):
        for z in pm:
            partner1 = V[-a * b * s, z]
            partner2 = V[z, -c * d * t]
            assert lee(a * u[0] + b * partner1[0]) <= 1
            assert lee(c * u[1] + d * partner2[1]) <= 1
            assert lee(u[i] + z * partner1[7 - i]) <= 1
print("Every local middle matching, both terminal orientations, and span test passed")
