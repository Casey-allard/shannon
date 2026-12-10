"""Independently check the finite-product Fourier certificate with rational arithmetic."""
from fractions import Fraction
from math import comb
from pathlib import Path
import subprocess
import tempfile


with tempfile.TemporaryDirectory() as build:
    binary = Path(build) / 'profiles'
    source = Path(__file__).with_name('minima.cpp')
    subprocess.run(['c++', '-std=c++17', '-O2', str(source), '-o', str(binary)], check=True)
    output = subprocess.check_output([binary], text=True)
(axis, diagonal) = [list(map(int, line.split())) for line in output.splitlines()]
# Inclusion-exclusion gives an independent check of the number of labeled profiles.
profile_count = sum((-1)**j * comb(7, j) * comb(55 - 17*j + 6, 6) for j in range(4))
assert diagonal[0] == profile_count == 12320868
assert axis[0] == 28
scale = 10**6
a = Fraction(618033, scale)
b = Fraction(554958, scale)
u, v = 1 + 2*a, 1 + 2*b
assert 1 - a - a*a > 0
assert 1/b > Fraction(3, 2) and 1 - b - 2*b*b + b**3 > 0
assert 175 / (u*u*v) < 17
zero = 55**2 * u*u*v*v / 1225
axis_contribution = u*u*v * Fraction(axis[1], scale) / 1225
diagonal_contribution = u*u * Fraction(diagonal[1], scale**2) / 1225
gap = zero + 2 * (axis_contribution + diagonal_contribution) - 55
assert gap == Fraction(29453845169577534277, 78125000000000000000000) > 0
print(f'Axis profiles {axis[0]}, minimum {axis[1]}, witness {axis[2:]}')
print(f'Diagonal profiles {diagonal[0]}, minimum {diagonal[1]}, witness {diagonal[2:]}')
print(f'Positive excess {gap}')
