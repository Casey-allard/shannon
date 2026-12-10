"""Exact homometry and third-order check, plus floating-point calibrations."""

from collections import Counter
from itertools import combinations, product
from math import cos, pi
from pathlib import Path
import json


def subtract(x, y):
    return tuple((a - b) % 7 for a, b in zip(x, y))


def verify_code(words):
    assert len(set(words)) == len(words)
    for x, y in combinations(words, 2):
        assert any(delta in (2, 3, 4, 5) for delta in subtract(x, y))


def local_profiles(words, q):
    """Return the Hamming-weight histogram at each occupied local center."""
    profiles = {}
    dimension = len(words[0])
    steps = [(step, sum(i != 0 for i in step))
             for step in product((-1, 0, 1), repeat=dimension)]
    for word in words:
        for step, weight in steps:
            center = tuple((x + s) % q for x, s in zip(word, step))
            counts = profiles.setdefault(center, [0] * (dimension + 1))
            counts[weight] += 1
    return profiles


def polynomial(profiles):
    coeffs = Counter()
    for counts in profiles.values():
        nonzero = [(k, c) for k, c in enumerate(counts) if c]
        for (k, a), (l, b), (m, c) in product(nonzero, repeat=3):
            coeffs[k, l + m] += a * b * c
    return coeffs


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def scale(c, poly):
    return tuple(c*a for a in poly)


def multiply(left, right):
    """Multiply in Z[h], h=2cos(2pi/7), using h^3=1+2h-h^2."""
    coeffs = [0]*5
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coeffs[i+j] += a*b
    for j in [4, 3]:
        coeffs[j-3] += coeffs[j]
        coeffs[j-2] += 2*coeffs[j]
        coeffs[j-1] -= coeffs[j]
    return tuple(coeffs[:3])


def field_power(x, n):
    result = (1, 0, 0)
    for _ in range(n):
        result = multiply(result, x)
    return result


def certified_negative(poly):
    den = 10**8
    lo, hi = 124697960, 124697961
    def minimal(t):
        return t**3 + den*t**2 - 2*den**2*t - den**3
    assert minimal(lo) < 0 < minimal(hi)
    # The cubic has exactly one positive root, by Descartes' rule.
    a, b, c = poly
    upper = a*den**2 + max(b*lo, b*hi)*den + max(c*lo**2, c*hi**2)
    assert upper < 0


def check_negative_skew():
    """The separated two-word code has disjoint three-point neighborhoods."""
    a2 = (1, 1, 0)
    z2 = (3, 2, 0)
    input_mass = (0, 0, 0)
    for count, value in [(2, (1, 0, 0)), (4, a2), (1, (0, 0, 0))]:
        centered = add(scale(7, value), scale(-2, z2))
        input_mass = add(input_mass, scale(count, field_power(centered, 3)))
    denominator = scale(7, field_power(scale(2, z2), 3))
    certified_negative(add(scale(-1000, input_mass), scale(-111, denominator)))
    certified_negative(add(scale(1000, input_mass), scale(110, denominator)))
    print("Certified sign on {0,3} in C7: -0.111 < kappa3 < -0.110")


def projected_coupling(words):
    """Exact numerator and denominator of the centered T_Z for our nine words."""
    size, n = len(words), len(words[0])
    total = 7**n
    one = (1, 0, 0)
    # a2=1+h since 2cos(3pi/7)*(1+2cos(2pi/7))=1.
    a2 = (1, 1, 0)
    z = add(one, scale(2, a2))
    amplitudes = [field_power(a2, i) for i in range(n+1)]
    normalizer = scale(size, field_power(z, n))
    cos2 = [(2,0,0), (0,1,0), (-2,0,1), (1,-1,-1)]
    cos2 += [cos2[3], cos2[2], cos2[1]]
    # The unnormalized one-coordinate projector onto {0,±1,±2}.
    kernel = [add(one, add(cos2[i], cos2[2*i % 7])) for i in range(7)]
    profiles = local_profiles(words, 7)
    numerator = (0, 0, 0)
    for x in product(range(7), repeat=n):
        field = (0, 0, 0)
        for weight, count in enumerate(profiles.get(x, [])):
            field = add(field, scale(count, amplitudes[weight]))
        centered = add(scale(total, field), scale(-1, normalizer))
        projection = (0, 0, 0)
        for word in words:
            term = one
            for delta in subtract(x, word):
                term = multiply(term, kernel[delta])
            projection = add(projection, term)
        residual = add(scale(total*int(x in words), one), scale(-1, projection))
        numerator = add(numerator, multiply(residual, field_power(centered, 3)))
    denominator = scale(total*size, field_power(normalizer, 3))
    return numerator, denominator


def exact_pair():
    p = [(0, 0, 0), (3, 0, 6), (0, 5, 1)]
    q = [(0, 0, 0), (5, 0, 5), (3, 1, 3)]
    sets = [
        [tuple((a + sign * b) % 7 for a, b in zip(x, y)) for x, y in product(p, q)]
        for sign in (1, -1)
    ]
    for words in sets:
        verify_code(words)
    spectra = [Counter(subtract(x, y) for x, y in product(words, repeat=2))
               for words in sets]
    assert spectra[0] == spectra[1]
    plus, minus = [polynomial(local_profiles(words, 7)) for words in sets]
    difference = {key: plus[key] - minus[key] for key in plus.keys() | minus.keys()
                  if plus[key] != minus[key]}
    assert difference == {(1, 5): 2, (2, 4): 2, (3, 3): 2}
    print("Exact coefficient differences", sorted(difference.items()))
    plus, denominator = projected_coupling(sets[0])
    minus, denominator_minus = projected_coupling(sets[1])
    assert denominator == denominator_minus
    delta = add(plus, scale(-1, minus))
    # -1.16 < delta T_Z < -1.14, proved by integer root isolation.
    certified_negative(add(scale(-100, delta), scale(-116, denominator)))
    certified_negative(add(scale(100, delta), scale(114, denominator)))
    print("Certified projected coupling difference: -1.16 < delta T_Z < -1.14")


def calibrate(words, q, a1, a2):
    n = len(words[0])
    size = len(words)
    z1 = 1 + 2 * a1
    z2 = 1 + 2 * a2
    cube = quartic = variance = 0.0
    for counts in local_profiles(words, q).values():
        x = sum(c * a1**i for i, c in enumerate(counts)) / z1**n
        y = sum(c * a2**i for i, c in enumerate(counts)) / z2**n
        cube += y * y * x
        quartic += (y * x)**2
        variance += y * y
    density = size / q**n
    normalized_cube = cube / (q**n * density**3)
    normalized_diagonal = density * variance / (q**n * density**3)
    normalized_quartic = quartic / (q**n * density**4)
    return normalized_cube, normalized_diagonal, normalized_quartic


def bernoulli_cube(n, p, a1, a2):
    """Cumulant expansion at a fixed center, divided by p^3."""
    z1 = 1 + 2 * a1
    z2 = 1 + 2 * a2
    uu = ((1 + 2 * a2**2) / z2**2)**n
    uv = ((1 + 2 * a1 * a2) / (z1 * z2))**n
    uuv = ((1 + 2 * a1 * a2**2) / (z1 * z2**2))**n
    return 1 + (1-p) * (uu+2*uv) / p + (1-p) * (1-2*p) * uuv / p**2


def main():
    exact_pair()
    check_negative_skew()
    root = Path(__file__).resolve().parents[3]
    certificates = root / "external/c7_proof_bundle/certificates"
    a1 = 1 / (2 * cos(pi / 7))
    a2 = 1 / (2 * cos(3 * pi / 7))
    theta = 7 * cos(pi / 7) / (1 + cos(pi / 7))
    psi_top = (1 + 2*a2*cos(6*pi/7)) / (1+2*a2)
    theta_pair_ratio = 1 + (7/theta-1) * psi_top**2
    print("q n M  normalized cubic  xi3=0 diagonal  normalized quartic  Bernoulli(theta) cubic  tensor theta pair cubic")
    for n, size in [(2, 10), (3, 33), (4, 108), (5, 367)]:
        path = certificates / f"witness_k{n}_{size}.json"
        words = list(map(tuple, json.loads(path.read_text())["words"]))
        verify_code(words)
        values = calibrate(words, 7, a1, a2)
        random_value = bernoulli_cube(n, (theta / 7)**n, a1, a2)
        print(7, n, size, *(f"{v:.8f}" for v in (*values, random_value, theta_pair_ratio**n)))
    base = [(i, 2*i % 5) for i in range(5)]
    for words in [base, [x+y for x, y in product(base, repeat=2)]]:
        values = calibrate(words, 5, 1 / (2*cos(pi/5)), -1 / (2*cos(2*pi/5)))
        assert all(abs(x-1) < 1.e-10 for x in values)
        print(5, len(words[0]), len(words), *(f"{v:.8f}" for v in values))


if __name__ == "__main__":
    main()
