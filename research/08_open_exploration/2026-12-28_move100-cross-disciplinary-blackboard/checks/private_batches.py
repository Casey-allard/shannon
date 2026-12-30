"""Exact controls for orbit cancellation and private batches."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb


def orbit_control(t):
    words = list(product(range(7), repeat=t))
    types = Counter(tuple(sorted(min(v, 7-v) for v in x)) for x in words)
    assert len(types) == comb(t+3, 3)
    for x, count in types.items():
        orbit = Counter(tuple(v*s % 7 for v, s in zip(y, signs))
                        for y in permutations(x)
                        for signs in product((-1, 1), repeat=t))
        assert len(orbit) == count and len(set(orbit.values())) == 1
    print("dimension, types", t, len(types))


def schedule_control(complement):
    graph = [sum(1 << j for j in range(7) if j != i
                 and (((j-i) % 7 in (1, 6)) != complement))
             for i in range(7)]
    b = 2 if complement else 3
    rho = F(3, 2)
    D = rho**2 - 1
    assert D >= F(7, 6)
    p = (rho-1)/D
    for support in range(1, 128):
        rows = [z for z in range(7) if support >> z & 1]
        local = F(0)
        for z in rows:
            d = 1 + (graph[z] & support).bit_count()
            local += F(1, d)
            # Fresh when in batch one, or closed neighborhood in batch two.
            assert p + (1-p)**d <= rho/d + p
        assert local <= b
    print("supports, complement, first probability", 127, complement, p)


if __name__ == "__main__":
    for t in range(1, 5):
        orbit_control(t)
    for flag in (False, True):
        schedule_control(flag)
