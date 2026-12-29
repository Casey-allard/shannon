"""Replay the seven overlapping square laws at rational prices."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def check(r):
    b = 7/r - 2
    a = 2-b
    height = 4/(1+b)
    keep = 7/(3*height)
    split = 2*b*b/(a*a+b*b)
    assert 0 <= keep <= 1 and 0 <= split <= 1
    states = [(b*b, [F(1)]*7)]
    for start in range(7):
        for bits in product((0, 1), repeat=3):
            weight = (1-b*b)/7
            u = [F(0)]*7
            for t, bit in enumerate(bits):
                u[(start+2*t) % 7] = bit*height
                weight *= keep if bit else 1-keep
            states.append((weight, u))
    assert sum(w for w, _ in states) == 1
    for i in range(7):
        mu = [F(0)]*4
        gram = [[F(0)]*4 for _ in range(4)]
        for weight, u in states:
            x, y = u[i], u[(i+1) % 7]
            s = 4-x-y
            for prob, z in ((split, s/2), ((1-split)/2, s), ((1-split)/2, 0)):
                v = [x, z, s-z, y]
                assert min(v) >= 0
                for j, val in enumerate(v):
                    mass = weight*prob*val
                    mu[j] += mass
                    for k in range(4):
                        gram[j][k] += mass*v[k]
        assert mu == [1]*4
        for j, k in product(range(4), repeat=2):
            dist = (j ^ k).bit_count()
            assert gram[j][k] == a**(2-dist)*b**dist


for r in [F(3), F(33, 10), F(33176672073940954, 10**16), F(7, 2)]:
    check(r)
print("Exact means and all second moments verified on seven squares at four rational prices.")
