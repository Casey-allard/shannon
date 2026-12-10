"""Rational enclosures for the exceptional-pair bound in dimension fourteen."""
from fractions import Fraction
from itertools import product


# a=1/(2 cos(pi/7)) is the unique positive root of this polynomial in (1/2,3/5).
def polynomial(x):
    return 1 - x - 2*x*x + x**3


lower = Fraction(5549581320873, 10**13)
upper = Fraction(5549581320874, 10**13)
assert Fraction(1, 2) < lower < upper < Fraction(3, 5)
assert polynomial(lower) > 0 > polynomial(upper)
theta_lower = 7 / (1 + 2*upper)
theta_upper = 7 / (1 + 2*lower)


def kernel(x, y, a):
    result = 1
    for i, j in zip(x, y, strict=True):
        distance = min((i - j) % 7, (j - i) % 7)
        if distance > 1:
            return 0
        if distance == 1:
            result *= a
    return result


def residual(delta):
    origin = (0,) * len(delta)
    return [x for x in product(range(7), repeat=len(delta))
            if not kernel(x, origin, lower) and not kernel(x, delta, lower)]


assert residual((2,)) == [(4,), (5,)]
assert residual((3,)) == [(5,)]
norm_two = 2 / (1 + lower)
norm_three = 1

entries = {
    5:561192, 12:561192, 15:1000003, 20:413586, 24:413586,
    25:745254, 27:745254, 29:561192, 30:561192, 33:81919,
    35:413586, 39:745254, 41:745254, 44:1000003, 46:413586,
}
weights = {divmod(i, 7): Fraction(w, 10**6) for i, w in entries.items()}
sites = residual((1, 3))
assert len(sites) == 31 and set(weights) <= set(sites)
minimum = min(sum(w * kernel(x, y, lower) for x, w in weights.items()) for y in sites)
norm_mixed = sum(w * v * kernel(x, y, upper)
                 for x, w in weights.items() for y, v in weights.items())
assert minimum > 1
improvements = (theta_lower - 2 - norm_two, theta_lower - 2 - norm_three,
                theta_lower**2 - 2 - norm_mixed)
margin = Fraction(3, 100)
assert min(improvements) > margin
assert 19573094 < theta_lower**14 < theta_upper**14 < 19573094 + margin
print('All 31 residual correlations exceed one.')
print('Every exceptional shape saves strictly more than 3/100 in the tensor theta bound.')
print('Dimension 14 with an exceptional pair: independence number at most 19573093.')

# Independently reconstruct the exception-free Schrijver primal in the real
# cyclotomic basis 1,t,t² (t=2*cos(2*pi/7)). Permute frequency coordinates on
# each fixed physical shape. The serialized weights give total orbit masses.
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
import json
from math import factorial, lcm
from pathlib import Path


zero = (0, 0, 0)
one = (1, 0, 0)
cosines = ((2, 0, 0), (0, 1, 0), (-2, 0, 1), (1, -1, -1))
a = (-1, 0, 1)


def add(x, y):
    return tuple(i + j for i, j in zip(x, y, strict=True))


def scale(c, x):
    return tuple(c * i for i in x)


def multiply(x, y):
    coeff = [0] * 5
    for i, v in enumerate(x):
        for j, w in enumerate(y):
            coeff[i + j] += v * w
    # t³ = 1+2t−t², evaluated from highest degree downward.
    for i in (4, 3):
        coeff[i - 3] += coeff[i]
        coeff[i - 2] += 2 * coeff[i]
        coeff[i - 1] -= coeff[i]
    return tuple(coeff[:3])


def power(x, n):
    value = one
    for _ in range(n):
        value = multiply(value, x)
    return value


@cache
def signed_permutation_sum(x, f):
    if not x:
        return one
    total = zero
    for value, multiplicity in Counter(f).items():
        remaining = list(f)
        remaining.remove(value)
        phase = x[0] * value % 7
        summand = multiply(cosines[min(phase, 7-phase)],
                           signed_permutation_sum(x[1:], tuple(remaining)))
        total = add(total, scale(multiplicity, summand))
    return total


lo, hi = Fraction(1), Fraction(3, 2)
for _ in range(120):
    mid = (lo + hi) / 2
    if mid**3 + mid**2 - 2*mid - 1 < 0:
        lo = mid
    else:
        hi = mid


def positive(x):
    return sum(min(c * lo**i, c * hi**i) for i, c in enumerate(x)) > 0


packet = Path(__file__).resolve().parents[2] / 'dual/cycle4_upper/exception_free_certificates.json'
tables = json.loads(packet.read_text())
assert [table['n'] for table in tables] == [4, 5, 6, 7]
for table in tables:
    n = table['n']
    entries = table['weights']
    denominator = lcm(*(row[4] for row in entries))
    frequencies = {}
    for label, constant, linear, quadratic, den in entries:
        frequency = tuple(map(int, label))
        assert len(frequency) == n and 3 in frequency and tuple(sorted(frequency)) == frequency
        assert frequency not in frequencies
        weight = add(scale(constant, one), add(scale(linear, a), scale(quadratic, power(a, 2))))
        weight = scale(denominator // den, weight)
        assert den > 0 and positive(weight)
        frequencies[frequency] = weight
    orbit_size = factorial(n) * 2**n
    normalizer = scale(denominator * orbit_size, power(add(one, scale(2, a)), n))
    shape_count = 0
    for shape in combinations_with_replacement(range(4), n):
        value = scale(denominator * orbit_size, one)
        for frequency, weight in frequencies.items():
            value = add(value, multiply(weight, signed_permutation_sum(shape, frequency)))
        nonzero = tuple(x for x in shape if x)
        if not nonzero:
            assert value == normalizer
        elif max(nonzero) == 1 or nonzero in ((2,), (3,), (1, 3)):
            assert value == zero
        else:
            assert value == zero or positive(value)
        shape_count += 1
    print(f'Exception-free dimension {n}: all {shape_count} physical shapes checked.')
