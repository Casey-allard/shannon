"""Exact sparse-marker controls using the previously checked menus."""

import runpy
from fractions import Fraction as F
from pathlib import Path

G = runpy.run_path(str(Path(__file__).with_name("reuse.py")))


def check(c):
    c = F(c)

    def v(t):
        t = F(str(t))
        x = t / 1024
        b = F(".109")
        assert 2 * b > (c + b * x) ** 2 - 1
        y = 1 + c * x + b * x * x
        for _ in range(10):
            y = y * y - x * x
            y = F(-(-y * 10**20 // 1), 10**20)
            x *= 2
        return [u / y for u in (x, x, 1, 1, x)]

    a, b, d, e, f, g = map(
        v, [".11963", ".41847", ".11371", ".59609", ".59291", ".21881"]
    )
    rot = G["rot"]
    join = G["join"]
    sites = [a, b, d, rot(e, 2), rot(join(rot(f, 3), g), 3)]
    from math import prod

    score = sum(
        prod(q[int(i)] for q, i in zip(sites, pat, strict=True) if i != "*")
        for pat in G["patterns"]
    )
    assert score > 1 + F(7, 10**7)
    print("PASS sparse slope", c, float(score - 1))


check("1.102869")

# Comparison at actual five-group weights.
t = F("3.25885888402")
assert 362 + 5 * F("1.111921") > t**5
a, b = F("1.1101"), F(".119")
assert 2 * b > (a + b / 66) ** 2 - 1
assert 362 + 5 * (a + b / 66) < t**5

# Gemini's rounded primal matrix. Verify the two reflection blocks.
d = F(".01775")
i, j, k = d / 2, d / 4, (1 - d) / 2
g, v = F(".001838"), F(".035730")
assert j > g and k * (j - g) > v * v
assert k > 2 * v * v / i + v * v / (j + g)
r = F("40.62019")
assert r * r < 1650
assert 5 * d + 330 * (1 - d) + 8 * v * r + 10 * g > F("335.8605")
print("PASS thresholds and weighted theta control")
