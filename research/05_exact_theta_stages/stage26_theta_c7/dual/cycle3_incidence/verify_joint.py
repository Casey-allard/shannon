"""Verify the joint four-point SA and cardinality witness using exact arithmetic.

The functions imported from the earlier checker rebuild the S3 x B4 orbit
indices and enclose elements of Q(cos(pi/7)). NumPy is used only with integers.
"""
import ast
from fractions import Fraction
from math import ceil, comb, floor
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import verify_four_point_cofaces as cofaces

DENSITY_SCALE = 10**11
WEIGHT_SCALE = 10**8
FRACTION_SCALE = 10**9
ZERO = (Fraction(0),)*3


def field_product(a, b):
    product = [Fraction(0)]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            product[i+j] += x*y
    for degree in (4, 3):
        coefficient = product[degree]
        product[degree-1] += coefficient/2
        product[degree-2] += coefficient/2
        product[degree-3] -= coefficient/8
    return tuple(product[:3])


def read_moments():
    pairs = cofaces.read_pinned(cofaces.PAIR, 'c721e9e2c9d511cb69c4ba6c3ef7303e7610e2124e91366bd506ae7edf4702e8')
    triples = cofaces.read_pinned(cofaces.TRIPLE, 'b590c99ce2db0e832b119843e5c7fb55aea3b7e159f26c25306a213daadc88a7')
    c_lo, c_hi = map(Fraction, triples['c_bracket'])
    assert pairs['c_bracket'] == triples['c_bracket']
    poly = lambda c: 8*c**3 - 4*c**2 - 4*c + 1
    assert Fraction(9, 10) < c_lo < c_hi < 1 and poly(c_lo) < 0 < poly(c_hi)
    q = {ast.literal_eval(k): tuple(map(Fraction, a))
         for k, a in pairs['dims']['d=4']['q_exact_qc'].items()}
    t = [None]*cofaces.SENTINEL + [ZERO]
    for key, value in triples['free_numerators'].items():
        t[int(key)] = (Fraction(value, triples['den_free']), *ZERO[1:])
    for key, coefficients in triples['pivot_qc'].items():
        t[int(key)] = tuple(map(Fraction, coefficients))
    assert all(value is not None for value in t)
    return q, t, c_lo, c_hi


def verify_lower_marginals(q, t, table, mass):
    pair_sum = [Fraction(0)]*3
    mass_less_two = (mass[0]-2, *mass[1:])
    for signature in sorted(set(map(tuple, cofaces.SIGNATURE))):
        indices = np.where((cofaces.SIGNATURE == signature).all(axis=1))[0]
        value = q[signature]
        for k in range(3):
            pair_sum[k] += len(indices)*value[k]
        if signature[2]+signature[3] == 0:
            assert value == ((1, 0, 0) if signature[0] == 4 else ZERO)
            continue
        counts = np.bincount(table[indices[0]], minlength=len(t))
        observed = tuple(sum(int(counts[i])*t[i][k] for i in np.flatnonzero(counts)) for k in range(3))
        assert observed == field_product(mass_less_two, value)
    assert tuple(pair_sum) == mass


def main():
    q, t, c_lo, c_hi = read_moments()
    theta = tuple(map(Fraction, (-1, 12, -8)))
    c = (Fraction(0), Fraction(1), Fraction(0))
    assert field_product(theta, (Fraction(1), Fraction(1), Fraction(0))) == tuple(7*v for v in c)
    square = field_product(theta, theta)
    mass = field_product(square, square)
    mass_lo, mass_hi = ((7*z/(1+z))**4 for z in (c_lo, c_hi))
    assert 3 < mass_lo < mass_hi < 122
    table, representatives = cofaces.archived_orbits()
    verify_lower_marginals(q, t, table, mass)

    pair_bounds = {k: cofaces.field_bounds(a, c_lo, c_hi) for k, a in q.items()}
    assert max(upper for k, (_, upper) in pair_bounds.items() if k[0] != 4) < Fraction(87, 1000)
    triple_bounds = [cofaces.field_bounds(a, c_lo, c_hi) for a in t]
    caps = np.array([floor(lo*DENSITY_SCALE) for lo, _ in triple_bounds], dtype=np.int64)
    assert caps[-1] == 0 and caps[:-1].min() > 0
    weights = cofaces.read_pinned(HERE/'triple_weights.json', '41aad6b026b9212fd0fe0fc818ca7f561f81ce35551c3b74faad38d0916104a6')
    assert len(weights) == cofaces.SENTINEL and all(type(i) is int for i in weights)
    weights = np.array(weights+[0], dtype=np.int64)
    # Check that every multiply and every row sum in the vectorized code fits int64.
    max_sum = 4*max(abs(int(v)) for v in weights)
    max_cap = int(caps.max())
    limit = np.iinfo(np.int64).max
    assert max_sum*(99*(FRACTION_SCALE//200)) < limit
    assert max_cap*FRACTION_SCALE < limit and max_cap*len(table) < limit

    max_residual = Fraction(0)
    min_slack = DENSITY_SCALE
    for i, (x, y) in enumerate(representatives):
        xy = int(((cofaces.POINTS[y]-cofaces.POINTS[x]) % 7) @ cofaces.BASE7)
        lower_pair = min(pair_bounds[tuple(cofaces.SIGNATURE[j])][0] for j in (x, y, xy))
        t_lo, t_hi = triple_bounds[i]
        assert t_hi <= Fraction(251, 1000)*lower_pair

        shifted = ((cofaces.POINTS-cofaces.POINTS[x]) % 7) @ cofaces.BASE7
        faces = np.stack((table[x], table[y], table[xy, shifted]), axis=1)
        cap = np.minimum(caps[i], caps[faces].min(axis=1))
        weight_sum = weights[i] + weights[faces].sum(axis=1)
        fraction = (FRACTION_SCALE//2
                    + weight_sum*(99*(FRACTION_SCALE//200))//(WEIGHT_SCALE+np.abs(weight_sum)))
        assert fraction.min() > 0 and fraction.max() < FRACTION_SCALE
        allocation = cap*fraction//FRACTION_SCALE
        usable = cap > 0
        assert (allocation[~usable] == 0).all()
        min_slack = min(min_slack, int(np.minimum(allocation, cap-allocation)[usable].min()))
        row_sum = Fraction(int(allocation.sum()), DENSITY_SCALE)
        max_residual = max(max_residual, abs(row_sum-(mass_lo-3)*t_lo),
                           abs(row_sum-(mass_hi-3)*t_hi))

    # Verify the local inverse, covering each possible overlap of two triples.
    g = [Fraction(-1, 4), Fraction(1, 12), Fraction(-1, 12), Fraction(1, 4)]
    for j in range(4):
        row_sum = (1+j)*g[j] + ((3-j)*g[j+1] if j < 3 else 0)
        assert row_sum == int(j == 3)
    n = len(table)
    k = n - 6*3**4
    falling = lambda a, b: 1 if b == 0 else a*falling(a-1, b-1)
    total_load = sum(Fraction(comb(4, j)*comb(n-4, 3-j)*falling(4, 4-j), k**(4-j))*abs(g[j])
                     for j in range(4))
    assert max_residual < Fraction(1964, 10**11)
    assert min_slack >= 2930 and total_load < Fraction(10305, 10**6)
    assert total_load*max_residual < Fraction(2024, 10**13) < Fraction(min_slack, DENSITY_SCALE)
    print("Pinned inputs, 30 exact triple-to-pair identities and 3,130 simultaneous rows verified.")
    print("Maximum trial residual < 1.964e-8. Least two-sided slack >= 2.930e-8.")
    print("Simultaneous correction on each independent quadruple < 2.024e-10.")
    print("Exact corrected allocation satisfies every row and every capacity.")


if __name__ == '__main__':
    main()
