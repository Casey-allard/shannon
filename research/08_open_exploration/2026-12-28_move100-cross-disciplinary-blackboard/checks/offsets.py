"""Seven cliques after discarding any one phase offset."""

from fractions import Fraction
from itertools import combinations, product

if not __debug__:
    raise ValueError("Assertions required")

Z = range(7)
for sign, h in product((-1, 1), Z):
    seen = set()
    for i in Z:
        tile = {
            ((i + a + h - 2) % 7, (-sign * (i + b)) % 7)
            for a, b in product((0, 1), (0, 2, 4))
        }
        assert len(tile) == 6 and not seen & tile
        for (u, y), (v, z) in combinations(tile, 2):
            assert (u - v) % 7 in (0, 1, 6) and (y - z) % 7 not in (1, 6)
        seen.update(tile)
    assert seen == {(u, y) for u, y in product(Z, repeat=2) if (u + sign * y) % 7 != h}

t = Fraction("3.258858884")
assert 2572 < 7 * t**5 < 2573
assert Fraction("3.25887985") ** 5 < Fraction(2573, 7)
assert 367 * Fraction(2573, 7) ** 215 > t**1080
assert (2573 - 3) > 7 * 367 and 6 * (2573 - 7 * 367) == 24
print("PASS 14 tilings and 1080-note conditional rate")
