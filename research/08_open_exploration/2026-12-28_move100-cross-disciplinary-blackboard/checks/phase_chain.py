"""Exact singleton exclusions in Z[r], r^3=2r^2+r-1."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(k, a):
    return tuple(k*x for x in a)


def mul(a, b):
    out = [0]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    for i in (4, 3):
        out[i-3] -= out[i]
        out[i-2] += out[i]
        out[i-1] += 2*out[i]
    return tuple(out[:3])


one, r = (1, 0, 0), (0, 1, 0)
powers = (r, mul(r, r), mul(mul(r, r), r))
assert powers[-1] == (-1, 1, 2)
assert 6*F(55495, 100000)**3 > 1  # interval from phase_support.py
cases = [(one, add(one, u)) for u in powers]
for u, v in combinations_with_replacement(powers, 2):
    if u == v == r:
        continue  # 1-2r < 0
    den = add(one, scale(-1, mul(u, u)), scale(-1, mul(v, v)))
    num = add(one, scale(-1, u), scale(-1, v))
    cases.append((num, den))
    for a in (u, v):
        cases.append((add(den, scale(-1, mul(a, num))), den))
count = 0
for h in product(range(6), repeat=3):
    remainder = add(one, *(scale(-i, a) for i, a in zip(h, powers)))
    for num, den in cases:
        for a in powers:
            assert mul(remainder, den) != mul(a, num)
            count += 1
for t in (0, 2, 3, 4):
    assert 59*(24+t) < 1764-16*t-(81 if t == 3 else 0)
print(count, 'singleton exclusions and all endpoint counts passed')
