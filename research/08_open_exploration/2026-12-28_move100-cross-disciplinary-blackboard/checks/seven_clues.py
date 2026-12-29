"""Exact local decoding and coupled-phase thresholds."""

from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def edges(x):
    return tuple(x[i] + x[(i + 1) % 7] for i in range(7))


def decode(y):
    return tuple(sum((-1)**j * y[(i+j) % 7] for j in range(7)) // 2 for i in range(7))


rows = [x for x in product(range(2), repeat=7) if max(edges(x)) <= 1]
assert len(rows) == 29
for s in range(7):
    for x in rows:
        y = list(edges(x))
        y[s] = (sum(y) - y[s]) % 2
        assert decode(y) == x
    for t in range(s):
        assert len({tuple(v for i,v in enumerate(edges(x)) if i not in (s,t))
                    for x in rows}) < len(rows)
# The third Fourier coefficient in the basis 1,...,zeta^5, zeta=exp(6 pi i/7).
assert len({tuple(v - x[-1] for v in x[:-1]) for x in rows}) == 29

q = Q("0.90098")
assert 8*q**3-4*q**2-4*q+1 > 0
r = Q("3.2588576710969")
assert 159 < 49*r < 160 and 2572 < 7*r**5 < 2573
assert 49*33//10 == 161
for n, isolated, bip in [(160,4,48),(161,2,29)]:
    loss = n*(1+q)*(1-n*(1+q)/(343*q))
    assert int(loss) == isolated and int(loss/(1-q)) == bip
    print(n, "at most", isolated, "isolated and", bip, "in bipartite components per mask")
print("PASS 29 chords, all seven erasures, ambiguity for all pairs of erasures")
