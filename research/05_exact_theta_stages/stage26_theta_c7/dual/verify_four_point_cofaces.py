"""Check the one-row necessary conditions for a cardinality-consistent SA4 lift.

Inputs are the archived exact Stage 22 d=4 pair and triple.  NumPy accelerates
integer orbit indexing and sums. Every reported inequality uses integer or
Fraction arithmetic, with outward rational enclosures in Q(cos(pi/7)).
"""
import ast
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import ceil, floor
from pathlib import Path

import numpy as np

RESEARCH = Path(__file__).resolve().parents[3]
PAIR = RESEARCH / '02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json'
TRIPLE = RESEARCH / '02_discovery_stages/stage22/cycle2/wedge_c/wc_c2_p3_q4_exact_cert.json'
SCALE = 10**10
SENTINEL = 3130
BASE7 = np.array([343, 49, 7, 1], dtype=np.int32)
POINTS = np.array(list(product(range(7), repeat=4)), dtype=np.int32)
MAGNITUDES = np.minimum(POINTS, 7 - POINTS)
SORTED = np.sort(MAGNITUDES, axis=1)
SIGNATURE = np.stack([(SORTED == j).sum(axis=1) for j in range(4)], axis=1)


def read_pinned(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def field_bounds(coefficients, c_lo, c_hi):
    intervals = [(1, 1), (c_lo, c_hi), (c_lo*c_lo, c_hi*c_hi)]
    pairs = [(min(v*a, v*b), max(v*a, v*b))
             for v, (a, b) in zip(coefficients, intervals)]
    return sum(a for a, _ in pairs), sum(b for _, b in pairs)


def archived_orbits():
    """Rebuild the certificate's lexicographic S3 x signed-permutation orbit IDs."""
    signatures = sorted({tuple(s) for s in SIGNATURE if s[2] + s[3]})
    key_weights = np.array([49**3, 49**2, 49, 1], dtype=np.int64)
    canonical_rows = {}
    ids = {}
    representatives = []
    for signature in signatures:
        x = np.array([i for i, count in enumerate(signature) for _ in range(count)])
        triple = (np.zeros(4, dtype=np.int32), x, POINTS)
        keys = []
        for i, j, k in permutations(range(3)):
            a, b = (triple[j] - triple[i]) % 7, (triple[k] - triple[i]) % 7
            pairs = np.minimum(7*a + b, 7*((-a) % 7) + ((-b) % 7))
            keys.append(np.sort(pairs, axis=1) @ key_weights)
        key = np.min(keys, axis=0)
        diff = (POINTS - x) % 7
        independent = (MAGNITUDES.max(axis=1) >= 2) & (np.minimum(diff, 7-diff).max(axis=1) >= 2)
        row = np.full(len(POINTS), SENTINEL, dtype=np.int16)
        for y in np.flatnonzero(independent):
            if key[y] not in ids:
                ids[key[y]] = len(ids)
                representatives.append((int(x @ BASE7), int(y)))
            row[y] = ids[key[y]]
        canonical_rows[tuple(x)] = row
    assert len(ids) == SENTINEL

    table = np.full((len(POINTS), len(POINTS)), SENTINEL, dtype=np.int16)
    for index, x in enumerate(POINTS):
        if MAGNITUDES[index].max() < 2:
            continue
        order = np.argsort(MAGNITUDES[index], kind='stable')
        sign = np.where(x > 3, -1, 1)
        y_indices = ((POINTS[:, order] * sign[order]) % 7) @ BASE7
        table[index] = canonical_rows[tuple(SORTED[index])][y_indices]
    assert all(table[x, y] == i for i, (x, y) in enumerate(representatives))
    assert np.array_equal(table, table.T)
    return table, representatives


def main():
    pairs = read_pinned(PAIR, 'c721e9e2c9d511cb69c4ba6c3ef7303e7610e2124e91366bd506ae7edf4702e8')
    triples = read_pinned(TRIPLE, 'b590c99ce2db0e832b119843e5c7fb55aea3b7e159f26c25306a213daadc88a7')
    c_lo, c_hi = map(Fraction, triples['c_bracket'])
    assert pairs['c_bracket'] == triples['c_bracket']
    poly = lambda z: 8*z**3 - 4*z**2 - 4*z + 1
    assert Fraction(9, 10) < c_lo < c_hi < 1 and poly(c_lo) < 0 < poly(c_hi)
    mass_lo = floor((7*c_lo/(1+c_lo))**4 * SCALE)
    mass_hi = ceil((7*c_hi/(1+c_hi))**4 * SCALE)
    assert 3*SCALE < mass_lo < mass_hi < 122*SCALE

    pair_vals = {ast.literal_eval(k): field_bounds(map(Fraction, coeff), c_lo, c_hi)
                 for k, coeff in pairs['dims']['d=4']['q_exact_qc'].items()}
    assert max(v[1] for k, v in pair_vals.items() if k[0] != 4) < Fraction(87, 1000)
    lo = np.zeros(SENTINEL+1, dtype=np.int64)
    hi = np.zeros_like(lo)
    for key, value in triples['free_numerators'].items():
        scaled = Fraction(value * SCALE, triples['den_free'])
        lo[int(key)], hi[int(key)] = floor(scaled), ceil(scaled)
    for key, coeff in triples['pivot_qc'].items():
        lower, upper = field_bounds(map(Fraction, coeff), c_lo, c_hi)
        lo[int(key)], hi[int(key)] = floor(lower*SCALE), ceil(upper*SCALE)
    assert lo.min() == 0 and lo[:SENTINEL].min() > 0
    assert int(hi.max()) * len(POINTS) < np.iinfo(np.int64).max

    table, reps = archived_orbits()
    smallest_lower = smallest_upper = None
    worst = None
    for index, (x, y) in enumerate(reps):
        xy = int(((POINTS[y] - POINTS[x]) % 7) @ BASE7)
        min_pair = min(pair_vals[tuple(SIGNATURE[p])][0] for p in (x, y, xy))
        assert Fraction(int(hi[index]), SCALE) <= Fraction(251, 1000)*min_pair
        shifted = ((POINTS - POINTS[x]) % 7) @ BASE7

        def capacity(bounds):
            faces = (bounds[table[x]], bounds[table[y]], bounds[table[xy, shifted]])
            return int(np.minimum(np.minimum.reduce(faces), bounds[index]).sum(dtype=np.int64))

        lower = Fraction(capacity(lo)*SCALE, (mass_hi-3*SCALE)*int(hi[index]))
        upper = Fraction(capacity(hi)*SCALE, (mass_lo-3*SCALE)*int(lo[index]))
        assert lower <= upper and lower > 1
        if smallest_lower is None or lower < smallest_lower:
            smallest_lower, worst = lower, (index, x, y)
        if smallest_upper is None or upper < smallest_upper:
            smallest_upper = upper
    assert smallest_lower >= Fraction(272786793797, 10**11)
    assert smallest_upper <= Fraction(272786793855, 10**11)
    index, x, y = worst
    print(f"Passed {len(reps)} triple rows. Minimum ratio is in [2.72786793797, 2.72786793855].")
    print(f"Minimum lower endpoint at orbit {index}, x={POINTS[x].tolist()}, y={POINTS[y].tolist()}.")


if __name__ == '__main__':
    main()
