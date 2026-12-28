"""Exact field checks for B86, plus finite entropy and likelihood controls."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import log
from terminal import h, ln

if not __debug__:
    raise RuntimeError("Run without -O")

lo, hi = Q(".55495813208"), Q(".55495813210")
v = 1-lo
T = 7/(1+2*hi)
s = T-1
assert (2+v*v)/(3-hi) < Q(".901")
assert 2/(3-hi) < Q(".82")
assert (7/(1+2*lo)-1)*Q("1.01") < 3-hi
assert 14 < T**3
assert 1-hi*(1-1/T) > 1/T
assert h(hi, False)-hi*ln(7/(1+2*lo)-1, True)+ln(
    (1-hi)**2+s*lo**2, False) > Q(".12834")
assert -2*ln(lo, False)-h(hi, False)-(1-hi)*ln(s, False) < Q(".12")


# Arithmetic modulo u^3-2u^2-u+1 on numerator coefficients.
def add(*args):
    return tuple(sum(col) for col in zip(*args))


def mul(a, b):
    c = [0]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    for i in (4, 3):
        c[i-1] += 2*c[i]
        c[i-2] += c[i]
        c[i-3] -= c[i]
    return tuple(c[:3])


one, zero, u = (1, 0, 0), (0, 0, 0), (0, 1, 0)
low, high = (-1, 0, 1), (0, 1, -1)
delta = [one, one, low, high, high, low, one]
p7 = add(one, u, u)
assert add(*delta) == p7
assert add(mul(low, u), mul(high, add(one, u))) == zero
# Projection against every heptagon letter is p times the zero-letter Gram row.
for j in range(7):
    row = add(delta[j], mul(u, add(delta[j-1], delta[(j+1) % 7])))
    assert row == mul(p7, one if j == 0 else u if j in (1, 6) else zero)

# A small exact parity mask control with arbitrary free-event probability.
for n in range(3, 7):
    for bit in (0, 1):
        a = Q(3, 11) if not bit else Q(1)
        mean = second = Q(0)
        for z in product((0, 1), repeat=n):
            if sum(z) % 2 != bit:
                continue
            for hits in product((0, 1), repeat=z.count(bit)):
                b = sum(hits)
                prob = a**b*(1-a)**(len(hits)-b)/2**(n-1)
                ratio = 2*b/(n*a)
                mean += prob*ratio
                second += prob*ratio**2
        assert mean == 1 and second-1 == (2/a-1)/n


def entropy(law, *indices):
    marginal = defaultdict(Q)
    for row, prob in law.items():
        marginal[tuple(row[i] for i in indices)] += prob
    assert sum(marginal.values()) == 1
    return -sum(float(x)*log(x) for x in marginal.values() if x)


def law_at(q):
    law = defaultdict(Q)
    for a, w, b, t in product((0, 1), repeat=4):
        x, y = (Q(4, 5) if w == a else Q(1, 5)), Q(1+a, 4)
        z = (b, t) if not a else (t, b)
        law[a, w, z] += x*(q if b else 1-q)*(y if t else 1-y)/2
    return law


def entropies(q):
    law = law_at(q)
    def ent(*indices):
        return entropy(law, *indices)
    return (ent(1)+ent(2)-ent(1, 2), ent(0, 2)-ent(2)-ent(0, 1, 2)
            +ent(1, 2), ent(0, 1, 2)-ent(1, 2), ent(1, 2))


a = Q(5, 9)
i, j, k, y = entropies(a)
for q in (Q(0), Q(1, 4), a, Q(3, 4), Q(1)):
    iq, jq, kq, yq = entropies(q)
    assert abs(i-iq-(jq-j)) < 1e-12
    binary = lambda t: -sum(float(x)*log(x) for x in (t, 1-t) if x)
    assert abs(y-yq-(binary(a)-binary(q)+kq-k)) < 1e-12
print("PASS hidden endpoint: signed mass, Gram, parity, redraw, entropy")
