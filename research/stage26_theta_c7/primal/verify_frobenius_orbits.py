"""Exact first feasibility test for the proposed order-nine orbit construction."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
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


def scalar_orbit_bound():
    """Check the PSD Cayley kernel used by the basis-independent nine-layer bound."""
    # Each nonzero scalar orbit of a ternary vector contributes three sign pairs.
    # Across the nonzero characters on F7, its nonzero dot products are uniform.
    coefficients = (87, 16, 9, 5, 3, 2, 2)
    offsets = [(v, coefficients[sum(x != 0 for x in v)])
               for v in product((-1, 0, 1), repeat=6) if any(v)]
    spectra = []
    for k in combinations_with_replacement(range(4), 6):
        # The nonzero signed ternary vectors appear in ± pairs. Scaling by
        # 1, 2, 3 gives all six multiples, with character sum 6 or −1.
        double_sum = sum(w * (6 if sum(x * y for x, y in zip(k, v)) % 7 == 0 else -1)
                         for v, w in offsets)
        assert double_sum % 2 == 0
        spectra.append(coefficients[0] + double_sum // 2)
    assert min(spectra) == 0 and spectra[0] == 8379
    theta_upper = Fraction(7**6 * coefficients[0], spectra[0])
    assert theta_upper == Fraction(69629, 57)
    # For c=cos(pi/9), 4c³−3c=1/2, increasing on (1/2,1). So c>15/16.
    c = Fraction(15, 16)
    assert 4*c**3 - 3*c < Fraction(1, 2)
    theta_c9_lower = 9*c/(1+c)
    assert theta_upper/theta_c9_lower < 281
    return {"scalar_theta_upper": str(theta_upper), "fourier_classes_checked": len(spectra),
            "scalar_maximum_layer_size_upper": 280}


if __name__ == "__main__":
    assert {x**3 % 7 for x in range(7)} == {0, 1, 6}
    # A pair separated before the field action becomes confusable after three steps.
    zero = (0,) * 6
    a = (3, 0, 0, 0, 0, 0)
    assert not near(zero, a) and near(orbit(zero)[3], orbit(a)[3])
    lower_numerator = 3258840750499041103495688991451
    denominator = 10**30
    # The 81-label code in C9^3 gives 81*s^3 words of length 18 for equal layers.
    assert 81 * 276**3 * denominator**18 < lower_numerator**18 < 81 * 277**3 * denominator**18
    print(json.dumps([inventory(3), inventory(6), scalar_orbit_bound()], indent=2))
