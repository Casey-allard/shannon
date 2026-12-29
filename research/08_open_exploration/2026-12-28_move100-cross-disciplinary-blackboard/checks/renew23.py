"""Classify six-choice regions and test for twenty messages after one step."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("free23.py")))
V, E, MAX, bits, extend, cover = (
    base[x] for x in ("V", "E", "MAX", "bits", "extend", "cover")
)


def canonical(fixed):
    images = []
    for step, s, t in product((1, -1), repeat=3):
        points = [V[i][::step] for i in fixed]
        for u, v in points:
            images.append(
                tuple(
                    sorted(
                        7 * ((s * (x - u)) % 7) + (t * (y - v)) % 7 for x, y in points
                    )
                )
            )
    return min(images)


# Translate any of the four frozen points to zero before reducing further.
fixed_sets = {canonical((0,) + L) for c in MAX for L in combinations(bits(c - 1), 3)}
assert len(fixed_sets) == 90


def shapes():
    for i, j in combinations_with_replacement(range(7), 2):
        pairs = [6] * 7
        pairs[i] -= 1
        pairs[j] -= 1
        for k in range(7):
            p = [k]
            for z in pairs:
                p.append(z - p[-1])
            if p[-1] == k and min(p) >= 0:
                yield tuple(p[:-1])


patterns = set(shapes())
assert len(patterns) == 28


def can_pack(v):
    @lru_cache(None)
    def compatible(a, k):
        u = v
        for i in bits(a):
            u &= E[i]
        return tuple(extend(u, k, 0))

    def test(p):
        # Rotate to start on a tight pair, then close the seven-row walk.
        i = next(j for j in range(7) if p[j] + p[(j + 1) % 7] == 6)
        p = p[i:] + p[:i]
        for a in compatible(0, p[0]):
            reach = {a}
            for k in p[1:]:
                reach = {d for b in reach for d in compatible(b, k)}
            if any(a in compatible(b, p[0]) for b in reach):
                return True
        return False

    return any(test(p) for p in patterns)


hard = []
for L in sorted(fixed_sets):
    region = (1 << 49) - 1
    for i in L:
        region &= E[i]
    if cover(region, 6):
        continue
    assert not can_pack(region)
    hard.append(L)
assert len(hard) == 6
print("No twenty-word extension in the six noncolorable cases:", hard)

# Label 0..6 is a ring, 7..9 are distinct isolated points.
maps = [
    [3, 3, 2, 2, 1, 1, 0, 0, 7, 7, 9, 9, 6, 6, 8, 7, 7, 9, 9, 5, 5, 8, 4, 4],
    [3, 3, 2, 1, 0, 7, 7, 8, 8, 6, 6, 9, 7, 7, 8, 8, 5, 5, 9, 4, 4],
    [3, 3, 2, 1, 1, 0, 0, 9, 7, 7, 8, 8, 6, 6, 9, 7, 7, 8, 8, 5, 9, 4, 4],
    [3, 3, 2, 1, 0, 7, 7, 6, 6, 8, 8, 7, 7, 5, 5, 9, 4, 4],
    [3, 3, 2, 1, 1, 0, 0, 7, 7, 6, 6, 9, 8, 8, 7, 7, 5, 9, 4, 4],
    [0, 0, 1, 2, 3, 3, 4, 4, 7, 7, 8, 8, 9, 9, 5, 7, 7, 9, 9, 6, 6],
]
assert len(maps) == len(hard)
for L, image in zip(hard, maps):
    region = (1 << 49) - 1
    for i in L:
        region &= E[i]
    lab = dict(zip(bits(region), image, strict=True))
    for i, x in lab.items():
        for j in bits(region & E[i]):
            y = lab[j]
            assert (
                0 <= x <= 9
                and x != y
                and (max(x, y) >= 7 or (x - y) % 7 in (2, 3, 4, 5))
            )
t = F(129, 40)
delta = t - 3
b = (7 + 2 * delta) / t
assert 1 < t / 3 <= b / 2 and 2 + delta <= b < t
assert 9 * b / 2 <= t * t and 10 + delta <= t * t and 3 * b <= t * b
print("PASS six ring maps and 3.225 renewal inequalities")
