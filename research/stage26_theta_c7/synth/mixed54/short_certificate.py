"""Verify the mixed pentagon–heptagon Fourier bound with small integer searches."""
from fractions import Fraction
from itertools import combinations_with_replacement, product


a = Fraction(618033, 10**6)
b = Fraction(554958, 10**6)
u = 1 + 2 * a
v = 1 + 2 * b
order = 7
total = 55


def check_positive_definite(size, weight):
    # The quadratic form is the first pivot times a square plus the form
    # of its Schur complement. Recursion checks positive definiteness exactly.
    matrix = [
        [Fraction(1) if i == j else weight if (i - j) % size in (1, size - 1) else Fraction(0)
         for j in range(size)]
        for i in range(size)
    ]
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        matrix = [
            [matrix[i][j] - matrix[i][0] * matrix[0][j] / pivot
             for j in range(1, len(matrix))]
            for i in range(1, len(matrix))
        ]


def axis_energy(counts):
    square_sum = sum(count * count for count in counts)
    adjacent_sum = sum(counts[i] * counts[(i + 1) % order] for i in range(order))
    return order * (square_sum + 2 * b * adjacent_sum) - v * total**2


def diagonal_energy(counts):
    mean = v * total / order
    squares = []
    for i, count in enumerate(counts):
        neighbors = counts[i - 1] + counts[(i + 1) % order]
        squares.append((count + b * neighbors - mean)**2)
    return order * sum(squares)


def axis_profiles():
    # The seven nonnegative deficits 16-n_i-n_(i+1) sum to two.
    for deficient_edges in combinations_with_replacement(range(order), 2):
        edge_sums = [16 - deficient_edges.count(i) for i in range(order)]
        doubled_counts = [
            sum((-1)**j * edge_sums[(i + j) % order] for j in range(order))
            for i in range(order)
        ]
        assert all(count % 2 == 0 for count in doubled_counts)
        counts = tuple(count // 2 for count in doubled_counts)
        assert sum(counts) == total and min(counts) >= 0
        assert all(counts[i] + counts[(i + 1) % order] == edge_sums[i] for i in range(order))
        yield counts


# For z_i=9n_i+5(n_(i-1)+n_(i+1))-149, invert the cyclic system.
inverse_numerators = (-559, 505, -350, 125, 125, -350, 505)
assert sum(inverse_numerators) == 1
assert [
    9 * inverse_numerators[i]
    + 5 * (inverse_numerators[i - 1] + inverse_numerators[(i + 1) % order])
    for i in range(order)
] == [19, 0, 0, 0, 0, 0, 0]


def recover_counts(offsets):
    numerators = [
        149 + sum(inverse_numerators[(i - j) % order] * z for j, z in enumerate(offsets))
        for i in range(order)
    ]
    if any(n % 19 for n in numerators):
        return None
    counts = tuple(n // 19 for n in numerators)
    if any(n < 0 or n > 16 for n in counts):
        return None
    assert sum(counts) == total
    return counts


witness = (5, 10, 7, 7, 10, 5, 11)
upper_energy = Fraction(47, 100)
assert diagonal_energy(witness) < upper_energy
# Exact upper bounds for the two square roots in the triangle inequality.
sqrt_energy_bound = Fraction(1814, 1000)
sqrt_order_bound = Fraction(265, 100)
assert order * upper_energy < sqrt_energy_bound**2
assert order < sqrt_order_bound**2
assert 5 - 9 * b > 0
assert 9 * sqrt_energy_bound + (5 - 9 * b) * 114 * sqrt_order_bound < 18
# ||7z-2||^2 = 49||z||^2-28. Evenness rounds ||z||^2 down to six.
assert Fraction(18**2 + 28, 49) < 8

candidate_count = 0
possible_profiles = set()
for offsets in product(range(-2, 3), repeat=order):
    if sum(offsets) != 2 or sum(z*z for z in offsets) > 6:
        continue
    candidate_count += 1
    profile = recover_counts(offsets)
    if profile is not None:
        possible_profiles.add(profile)
assert candidate_count == 483
assert possible_profiles == {witness[i:] + witness[:i] for i in range(order)}
diagonal_minimum = min(map(diagonal_energy, possible_profiles))
axes = set(axis_profiles())
assert len(axes) == 28
axis_minimum = min(map(axis_energy, axes))
check_positive_definite(5, a)
check_positive_definite(7, b)
assert 175 / (u*u*v) < 17
zero_contribution = total**2 * u*u*v*v / 1225
axis_contribution = u*u*v * axis_minimum / 1225
diagonal_contribution = u*u * diagonal_minimum / 1225
excess = zero_contribution + 2 * (axis_contribution + diagonal_contribution) - total
assert excess == Fraction(29453845169577534277, 78125000000000000000000) > 0
print(f'Axis: {len(axes)} profiles, minimum {axis_minimum}')
print(f'Diagonal: {candidate_count} bounded offsets, {len(possible_profiles)} profiles, minimum {diagonal_minimum}')
print(f'Positive excess {excess}')

# For an arbitrary auxiliary graph, the normalized handle coefficient is 1/s.
theta_threshold = (total**2 * v*v + 2 * v * axis_minimum + 2 * diagonal_minimum) / (49 * total)
assert theta_threshold == Fraction(15312632046687, 3062500000000)
assert theta_threshold < 17 * v / 7
assert 5 / (u*u) > 1
general_excess = total * (theta_threshold / 5 - 1)
assert general_excess == Fraction(1452513557, 3062500000000) > 0
print(f'Auxiliary theta threshold {theta_threshold}, excess at five {general_excess}')
