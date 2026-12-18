"""Check an integer positive-definite kernel for the nine-twist exclusion graph.

The Cayley group is F_7^6. Forbidden differences are the union over j of
T^j ({0,1,-1}^6), excluding zero, where T sends each triple (a,b,c) to
(2c,a,b). The following certificate requires only the Python standard library.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json


PAIRS = list(combinations_with_replacement(range(4), 2))
COEFFICIENTS = (83, 60, 33, 20, 15, 18, 29, 11, 17, 12, 11, 5, 12, 5, 1, 8, 8, 10)
ZERO = (0,) * 6


def twist(x):
    a, b, c, d, e, f = x
    return (2*c % 7, a, b, 2*f % 7, d, e)


def index(point):
    """Quotient by coordinate signs and swapping aligned coordinates."""
    mags = [min(x, (-x) % 7) for x in point]
    return tuple(PAIRS.index(tuple(sorted((mags[i], mags[i+3])))) for i in range(3))


def rotations(point):
    images = []
    for _ in range(9):
        images.append(point)
        point = twist(point)
    assert point == images[0]
    return images


def coefficient_classes():
    classes = {}
    for x in product((0, 1, 6), repeat=6):
        if x == ZERO:
            continue
        orbit = rotations(x)
        key = tuple(sorted({index(y) for y in orbit}))
        classes.setdefault(key, set()).update(orbit)
    assert len(classes) == len(COEFFICIENTS)
    return classes


def check():
    classes = coefficient_classes()
    kernel = {ZERO: 398}
    for coeff, key in zip(COEFFICIENTS, sorted(classes), strict=True):
        for x in classes[key]:
            assert x not in kernel
            kernel[x] = coeff

    # Invariance under all six nonzero scalars follows from T^3=2I and
    # sign invariance. Verify the invariance, then use projective lines.
    lines = []
    for x in kernel:
        if x == ZERO:
            continue
        orbit = [tuple(a*t % 7 for t in x) for a in range(1, 7)]
        assert all(kernel[pt] == kernel[x] for pt in orbit)
        if min(orbit) == x:
            lines.append((x, kernel[x]))
    assert 1 + 6*len(lines) == len(kernel)
    # Confirm constant coefficients on each class of signed and aligned-pair
    # symmetries, including the zero extension off the forbidden set.
    by_orbit = {}
    for x in product(range(7), repeat=6):
        w = kernel.get(x, 0)
        assert by_orbit.setdefault(index(x), w) == w
    # A nonzero line contributes 6w when freq is orthogonal to it and -w
    # otherwise. The frequency group has the same coordinate symmetries.
    spectrum = Counter()
    for triple in product(PAIRS, repeat=3):
        a, b, c = triple
        freq = (a[0], b[0], c[0], a[1], b[1], c[1])
        value = kernel[ZERO] + sum(
            weight * (6 if sum(x*y for x, y in zip(freq, row)) % 7 == 0 else -1)
            for row, weight in lines)
        assert value >= 0
        spectrum[value] += 1
    mass = sum(kernel.values())
    assert sum(spectrum.values()) == 1000
    assert mass == max(spectrum)
    bound = Fraction(7**6 * kernel[ZERO], mass)
    assert bound < 4 * 188
    assert bound / Fraction(135, 31) < 173
    print(json.dumps({"kernelAtZero": kernel[ZERO], "kernelMass": mass,
                      "supportSize": len(kernel), "projectiveLines": len(lines),
                      "frequencyClasses": sum(spectrum.values()),
                      "minimumFourierCoefficient": min(spectrum),
                      "fourierClassHistogram": dict(sorted(spectrum.items())),
                      "thetaUpper": str(bound), "cliqueOrbitCap": 187,
                      "thetaProductOrbitCap": 172}, indent=2))


if __name__ == "__main__":
    check()
