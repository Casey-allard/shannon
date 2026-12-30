"""Exact constants and local incidence checks for PHASE_SUPPORT.md."""
from fractions import Fraction as F
from itertools import product

lo, hi = F(55495, 100000), F(555, 1000)


def cubic(x):
    return x**3 - 2*x*x - x + 1


# Strictly decreasing on [1/2,1], which contains 1/(2cos(pi/7)).
assert cubic(lo) > 0 > cubic(hi)
assert (7/(1+2*hi))**3 > F(73, 2)
assert 5*hi**3 < 1
assert 24*24 < 2*(343-49)
assert 59*28 < 6*(343-51)
cube = list(product((-1, 0, 1), repeat=3))


def close(v, w):
    return max(abs(a-b) for a, b in zip(v, w)) <= 1


boxes = {v: {z for z in cube if close(v, z)} for v in cube if any(v)}
# Union mask -> maximum upper bound on total weight of selected neighbors.
states = {0: F(0)}
for v, box in boxes.items():
    d = sum(map(abs, v))
    assert len(box) == 2**d * 3**(3-d)
    mask = sum(1 << cube.index(z) for z in box)
    for s, weight in list(states.items()):
        states[s | mask] = max(states.get(s | mask, 0), weight + hi**d)
    for w, other in boxes.items():
        if d == 2 and not close(v, w):
            assert len(other & box)*2 <= len(other)
            assert len(other | box) >= 16
assert min(s.bit_count() for s, weight in states.items() if weight >= 1) == 16
pentagon = [(i, 2*i % 5) for i in range(5)]
for v, w in product(pentagon, repeat=2):
    assert v == w or any((a-b) % 5 in (2, 3) for a, b in zip(v, w))
print('Cubic, support counts,', len(states), 'local unions and C5 diagonal passed')
