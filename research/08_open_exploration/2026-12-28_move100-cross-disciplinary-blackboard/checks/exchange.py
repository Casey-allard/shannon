"""Exact exchange controls. The tensor proof is in TEMPERATURE.md."""
from fractions import Fraction as Q
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("enable assertions")


def distance(i, j, q):
    return min((i-j) % q, (j-i) % q)


def entry(x, y, s, q):
    ds = [distance(i, j, q) for i, j in zip(x, y)]
    return s**sum(ds) if max(ds) <= 1 else 0


def energy(p, s, q):
    return sum(a*b*entry(x, y, s, q) for x, a in p.items() for y, b in p.items())


# Every intersecting pair of one-site neighborhoods fits on an induced P5.
R = range(7)
hood = [{j for j in R if distance(i, j, 7) <= 1} for i in R]
for a, b in combinations(hood, 2):
    if a & b:
        assert any(a | b <= {(j+t) % 7 for j in range(5)} for t in R)

# Integer direction on P6, sharper analytic threshold via cosine in the note.
d = (-4, 7, -9, 9, -7, 4, 0)
assert sum(d) == 0 and sum(t < 0 for t in d) == 3
for s in (Q(14, 25), Q(57, 100)):
    assert 3*s*s < 1
    p = {(i,): Q(1, 7) for i in R}
    q = {(i,): p[i,]+Q(d[i], 70) for i in R}
    assert min(q.values()) > 0 and sum(q.values()) == 1
    assert energy(q, s, 7) < energy(p, s, 7)
    # This triple is not stationary. Its first variation is negative.
    triple = {(i,): Q(1, 3) for i in (0, 2, 4)}
    split = dict(triple)
    split[4,] = split[5,] = Q(1, 6)
    assert energy(split, s, 7) == (5+s)/18 < energy(triple, s, 7)

# Exact pentagon control above its PSD threshold, including a nonlinear keyed product.
for s in (Q(2, 3), Q(4, 5), Q(1)):
    for code in ([(a, 2*a % 5) for a in range(5)],
                 [(a, 2*a % 5, b, (2*b+a*a) % 5) for a,b in product(range(5), repeat=2)]):
        p = {x: Q(1, len(code)) for x in code}
        assert energy(p, s, 5) == Q(1, len(code))
        for x in product(range(5), repeat=len(code[0])):
            assert sum(entry(x, y, s, 5) for y in code) >= 1

# One-use hard gas. Verify finite polynomial and the energy balance.
for q, expected in [(5, [1, 5, 5]), (7, [1, 7, 14, 7])]:
    coeff = [0]*len(expected)
    states = []
    for x in product(range(2), repeat=q):
        e = sum(x[i-1]*x[i] for i in range(q))
        states.append((sum(x), e))
        if not e:
            coeff[sum(x)] += 1
    assert coeff == expected
    for mu, winner in [(Q(1,2), (q//2, 0)), (Q(3,2), (q//2+1, 1))]:
        top = max(mu*k-e for k,e in states)
        assert {(k,e) for k,e in states if mu*k-e == top} == {winner}
print("Exchange, pentagon, keyed product and gas controls passed")
