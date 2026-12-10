"""Exact first feasibility test for the proposed order-nine orbit construction."""

from collections import Counter
from itertools import combinations, product
import json


def orbit(point):
    """Multiply each F_7[z]/(z^3-2) block by z, using the polynomial basis."""
    value = point
    images = []
    for _ in range(9):
        images.append(value)
        value = tuple(coordinate for i in range(0, len(point), 3)
                      for coordinate in (2 * value[i + 2] % 7, value[i], value[i + 1]))
    assert value == point
    assert images[3] == tuple(2 * x % 7 for x in point)
    return images


def near(left, right):
    return all((x - y) % 7 in (0, 1, 6) for x, y in zip(left, right, strict=True))


def inventory(dimension):
    # Distinct labels conflict in the complement of C9 unless adjacent in C9.
    pairs = [(i, j) for i, j in combinations(range(9), 2) if (j-i) not in (1, 8)]
    assert len(pairs) == 27
    conflicts = Counter()
    small_survivors = []
    for point in product(range(7), repeat=dimension):
        images = orbit(point)
        count = sum(near(images[i], images[j]) for i,j in pairs)
        conflicts[count] += 1
        if dimension == 3 and count == 0:
            small_survivors.append(images)
    result = {"dimension": dimension, "seed_points": 7**dimension,
              "survive_within_orbit": conflicts[0], "conflict_histogram": dict(sorted(conflicts.items()))}
    if dimension == 3:
        result["maximum_compatible_seed_points"] = small_optimum(small_survivors)
    return result


def small_optimum(orbits):
    """Exact maximum independent set by include/exclude on the surviving d=3 seeds."""
    from functools import cache

    forbidden = [0] * len(orbits)
    comparisons = [(i, j) for i in range(9) for j in range(9) if (j-i) % 9 not in (1, 8)]
    for i, j in combinations(range(len(orbits)), 2):
        if any(near(orbits[i][a], orbits[j][b]) for a,b in comparisons):
            forbidden[i] |= 1 << j
            forbidden[j] |= 1 << i

    @cache
    def best(allowed):
        if not allowed:
            return 0
        first = allowed & -allowed
        remainder = allowed ^ first
        return max(best(remainder), 1 + best(remainder & ~forbidden[first.bit_length()-1]))

    return best((1 << len(orbits)) - 1)


if __name__ == "__main__":
    assert {x**3 % 7 for x in range(7)} == {0, 1, 6}
    # A pair separated before the field action becomes confusable after three steps.
    zero = (0,) * 6
    a = (3, 0, 0, 0, 0, 0)
    assert not near(zero, a) and near(orbit(zero)[3], orbit(a)[3])
    lower_numerator = 3258840750499006377651695167198
    denominator = 10**30
    # The 81-label code in C9^3 gives 81*s^3 words of length 18 for equal layers.
    assert 81 * 276**3 * denominator**18 < lower_numerator**18 < 81 * 277**3 * denominator**18
    print(json.dumps([inventory(3), inventory(6)], indent=2))
