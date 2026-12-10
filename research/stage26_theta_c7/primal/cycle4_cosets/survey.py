"""List the physical equivalence classes in four fixed 400-parent charts."""
from itertools import permutations, product
from pathlib import Path
import json
import sys

import numpy as np

STAGE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(STAGE / 'synth/cycle3_cosets'))
from review import PLANES, check_rows


def kernel_basis(checks):
    rows = checks.copy() % 7
    pivots = []
    for col in range(7):
        i = len(pivots)
        if i == 4:
            break
        nonzero = np.flatnonzero(rows[i:, col])
        if not len(nonzero):
            continue
        k = i + int(nonzero[0])
        rows[[k, i]] = rows[[i, k]]
        rows[i] = rows[i] * pow(int(rows[i, col]), -1, 7) % 7
        for k in range(4):
            if k != i:
                rows[k] = (rows[k] - rows[k, col]*rows[i]) % 7
        pivots.append(col)
    free = [j for j in range(7) if j not in pivots]
    assert len(free) == 3
    generator = np.zeros((3, 7), dtype=np.int16)
    generator[:, free] = np.eye(3, dtype=np.int16)
    generator[:, pivots] = -rows[:, free].T % 7
    assert not np.any((checks @ generator.T) % 7)
    return generator


def canonical(generator, triples, signs):
    # Normalize each ordered basis of physical columns, with signs up to global negation.
    bases = generator.T[triples]
    adjugates = np.stack([np.cross(bases[:, 1], bases[:, 2]),
                          np.cross(bases[:, 2], bases[:, 0]),
                          np.cross(bases[:, 0], bases[:, 1])], axis=1)
    determinants = np.sum(bases[:, 0]*adjugates[:, 0], axis=1) % 7
    invert = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int16)
    independent = determinants != 0
    normalized = (adjugates[independent] @ generator) * invert[determinants[independent], None, None] % 7
    transformed = (normalized[:, None] * signs[None, :, :, None]).reshape(-1, 3, 7) % 7
    encode = np.array([49, 7, 1], dtype=np.int16)
    signless = np.minimum(encode @ transformed, encode @ (-transformed % 7))
    sorted_columns = np.sort(signless, axis=1)
    first = np.lexsort(sorted_columns.T[::-1])[0]
    return tuple(map(int, sorted_columns[first]))


def survey():
    triples = np.array(list(permutations(range(7), 3)))
    signs = np.array([(1, a, b) for a, b in product((1, -1), repeat=2)], dtype=np.int16)
    ternary = np.array(list(product((-1, 0, 1), repeat=7)), dtype=np.int16)
    encode = np.array([343, 49, 7, 1], dtype=np.int16)
    classes = {}
    for family, plane in enumerate(PLANES):
        columns, extras = check_rows(plane)
        for i, extra in enumerate(extras):
            checks = np.vstack([columns.T, extra]).astype(np.int16)
            key = canonical(kernel_basis(checks), triples, signs)
            if key not in classes:
                differences = ((ternary @ checks.T) % 7) @ encode
                assert np.count_nonzero(differences == 0) == 1
                classes[key] = dict(chart=[family, i], degree=len(np.unique(differences))-1,
                                    rows=checks.tolist(), multiplicity=0)
            classes[key]['multiplicity'] += 1
    assert len(classes) == 1087 and sum(c['multiplicity'] for c in classes.values()) == 1600
    return sorted(classes.values(), key=lambda x: (x['degree'], x['chart']))


if __name__ == '__main__':
    print(json.dumps(survey(), separators=(',', ':')))
