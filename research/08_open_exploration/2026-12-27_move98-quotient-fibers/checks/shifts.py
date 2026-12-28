"""Exact local identities for the partial-coset lift, without matrix libraries."""
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")

F = range(7)
Q = list(product(F, repeat=2))


def project(point):
    a, b, c = point
    return ((b-2*a) % 7, (c-3*a) % 7)


def lift(x, t):
    return (t, (x[0]+2*t) % 7, (x[1]+3*t) % 7)


nu = {project(p): p[0] % 7 for p in product((-1, 0, 1), repeat=3)}
assert len(nu) == 27 and nu[0, 0] == 0
words = [(x, t, lift(x, t)) for x in Q for t in F]
assert len({p for _, _, p in words}) == 343
for x, t, p in words:
    assert project(p) == x
    for y, s, q in words:
        delta = tuple((b-a) % 7 for a, b in zip(x, y))
        near = all(abs(a-b) in (0, 1, 6) for a, b in zip(p, q))
        assert near == (nu.get(delta) == (s-t) % 7)

# Column s maps to s-v. Independently convolve coefficients in F7[u]/u^7.
for s, v, k in product(F, repeat=3):
    lhs = sum(comb(s, j)*comb((-v) % 7, k-j) for j in range(k+1)) % 7
    assert lhs == comb((s-v) % 7, k) % 7
    if k == 0:
        assert lhs == 1
print("PASS: 117649 ordered cube pairs, 343 translated coefficients")

cycle = [(1, 2), (1, 2), (5, 3)]
assert all(sum(column) % 7 == 0 for column in zip(*cycle))
assert [nu[d] for d in cycle] == [6, 6, 1]
assert sum(nu[d] for d in cycle) % 7 == 6
assert (nu[1, 2] + nu[6, 5]) % 7 == 0
print("PASS: nonzero triangle sum and two-coordinate cancellation")
