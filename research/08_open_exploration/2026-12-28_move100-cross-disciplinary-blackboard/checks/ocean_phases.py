"""Exact comparisons for the same notes with different time and phase choices."""

import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ocean_cover import box, data, library


def witness(name):
    lines = (data / f"ocean_{name}.txt").read_text().splitlines()
    w = dict(tuple(map(int, line.split())) for line in lines)
    assert len(w) == len(lines) and min(w.values()) > 0
    assert all(0 <= i < 7**5 for i in w)
    return w


def orbit(x):
    return [(x // 7**j) + (x % 7**j) * 7 ** (5 - j) for j in range(5)]


def cost(w, S):
    return F(sum(w.values()), min(sum(w.get(y, 0) for y in box(x)) for x in S))


flow = witness("flow")
balance = [0] * 2401
for i, v in flow.items():
    balance[i % 2401] += v
    balance[i // 7] -= v
assert not any(balance)
assert cost(flow, library) < F("380.549")
two = {y for x in library for y in orbit(x)[:2]}
three = {y for x in library for y in orbit(x)[:3]}
five = {y for x in library for y in orbit(x)}
assert (len(two), len(three), len(five)) == (2566, 3660, 5495)
assert cost(witness("two"), two) < F("396.016")
packing = witness("three")
assert packing.keys() <= three
load = [0] * 16807
for i, v in packing.items():
    for j in box(i):
        load[j] += v
assert sum(packing.values()) > 413 * max(load)
print(
    "PASS flow, two shifts and three-shift dual",
    cost(flow, library),
    sum(packing.values()),
    max(load),
)

a, b = F("0.55495813"), F("0.55495814")
assert a**3 - 2 * a * a - a + 1 > 0 > b**3 - 2 * b * b - b + 1
assert F("401.94") < (7 / (1 + 2 * b)) ** 5 < (7 / (1 + 2 * a)) ** 5 < 402
coeff = {}
for x, v in witness("harmonic").items():
    assert x == min(orbit(x)) and x in five
    for y in orbit(x):
        coeff[y] = v

# Exact polynomial response at every possible five-note word.
rows = [[0] * 6 for _ in range(16807)]
for i, v in coeff.items():
    digits = [(i // p) % 7 for p in (1, 7, 49, 343, 2401)]
    for shifts in product((-1, 0, 1), repeat=5):
        j = sum(
            (d + e) % 7 * p
            for d, e, p in zip(digits, shifts, (1, 7, 49, 343, 2401), strict=True)
        )
        rows[j][5 - shifts.count(0)] += v


def response(i, t):
    return sum(n * t**k for k, n in enumerate(rows[i]))


m = min(response(i, a) for i in five)
q = sum(v * response(i, b) for i, v in coeff.items())
assert m > 0 and q / m**2 < F("401.877")
print(
    "PASS five rotations",
    len(five),
    float(q / m**2),
    float(min(response(i, a) for i in range(16807)) / m),
)
assert min(response(i, a) for i in range(16807)) > F("0.99059") * m
assert sum(coeff.values()) < F("401.877") * m
assert (1 - F("401.877") / F("401.94")) / (1 - F("0.99059")) > F("0.0166")

# The cyclic symmetry reduces all lines to those parallel to the first axis.
scale = 10**8
major = [scale * int(i in five) for i in range(16807)]
for i, n in witness("major").items():
    assert i == min(orbit(i))
    for x in set(orbit(i)):
        major[x] += n
assert max(major) < 3 * scale and sum(major) * 1000000 < 973656 * 16807 * scale
C = [
    10000000000,
    -9009688679,
    6234898019,
    -2225209340,
    -2225209340,
    6234898019,
    -9009688679,
]


def cubic(t):
    return 8 * t**3 + 4 * t**2 - 4 * t - 1


for c in C[1:4]:
    assert cubic(F(c - 1, 10**10)) * cubic(F(c + 1, 10**10)) < 0
for i in range(0, 16807, 7):
    for j in range(7):
        raw = sum(C[(k - j) % 7] * major[i + k] for k in range(7))
        assert 2 * (abs(raw) + 7 * 3 * scale) * 10**7 < 7 * 10**10 * scale
assert F("0.973656") + sum(3**k for k in range(5)) * F(1, 10**7) < F("0.97367")
print("PASS near theta occupancy at most 0.97367")
