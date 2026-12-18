"""Prove the eleven-coset obstruction on all affine syndrome planes."""
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

DIRECTORY = Path(__file__).resolve().parent
TERNARY = np.array(list(product((-1, 0, 1), repeat=7)), dtype=np.int16)
ENCODE = np.array([343, 49, 7, 1], dtype=np.int16)
DIRECTIONS = np.array([(x, y) for x, y in product(range(7), repeat=2)
                       if (x, y) < (-x % 7, -y % 7)], dtype=np.int16)
INDEX = {tuple(point): i for i, point in enumerate(DIRECTIONS)}


def direction_bit(x, y):
    pair = (x % 7, y % 7)
    return 1 << INDEX[min(pair, (-x % 7, -y % 7))]


def evaluate_directions_on_planes():
    """RREF describes each linear 2-plane in F7^4 once."""
    bases = []
    for i, j in combinations(range(4), 2):
        free = [(0, k) for k in range(i + 1, 4) if k != j]
        free.extend((1, k) for k in range(j + 1, 4))
        for values in product(range(7), repeat=len(free)):
            basis = np.zeros((2, 4), dtype=np.int16)
            basis[0, i] = basis[1, j] = 1
            for (row, col), value in zip(free, values):
                basis[row, col] = value
            bases.append(basis)
    assert len(bases) == 2850
    return (DIRECTIONS @ np.array(bases) % 7) @ ENCODE


def directly_excluded_masks():
    masks = np.zeros(1 << 24, dtype=bool)
    square = [(0, 1), (1, 0), (1, 1), (1, -1)]
    for a, b, c, d in product(range(7), repeat=4):
        if (a*d - b*c) % 7:
            mask = sum(direction_bit(a*x + b*y, c*x + d*y) for x, y in square)
            masks[mask] = True
    for x, y in [(0, 1)] + [(1, j) for j in range(7)]:
        masks[sum(direction_bit(k*x, k*y) for k in (1, 2, 3))] = True
    # A superset of an excluded set of forbidden differences is excluded too.
    for i in range(24):
        blocks = masks.reshape(-1, 2, 1 << i)
        blocks[:, 1] |= blocks[:, 0]
    return masks


def exact_plane(mask):
    """Enumerate compatible subsets through zero. Translation suffices here."""
    points = list(product(range(7), repeat=2))
    adjacency = [sum(1 << j for j, (a, b) in enumerate(points)
                     if (a, b) != (x, y) and not mask & direction_bit(a-x, b-y))
                 for x, y in points]
    best = [0]

    def extend(selected, remaining):
        nonlocal best
        if len(selected) > len(best):
            best = selected
        while len(selected) + remaining.bit_count() > len(best):
            bit = remaining & -remaining
            remaining ^= bit
            v = bit.bit_length() - 1
            extend(selected + [v], remaining & adjacency[v])

    extend([0], adjacency[0])
    return best


def screen():
    images = evaluate_directions_on_planes()
    trivial = directly_excluded_masks()
    powers = 1 << np.arange(24, dtype=np.int64)
    classes = json.loads((DIRECTORY / 'classes.json').read_text())
    exceptions = []
    for i, case in enumerate(classes):
        checks = np.asarray(case['rows'], dtype=np.int16)
        forbidden = np.zeros(2401, dtype=np.uint8)
        forbidden[((TERNARY @ checks.T) % 7) @ ENCODE] = 1
        masks = forbidden[images] @ powers
        for plane in np.flatnonzero(~trivial[masks]):
            mask = int(masks[plane])
            witness = exact_plane(mask)
            exceptions.append(dict(chart=i, plane=int(plane), mask=mask,
                                   alpha=len(witness), witness=witness))
    assert len(exceptions) == 6 and max(item['alpha'] for item in exceptions) == 9
    square_mask = sum(direction_bit(x, y) for x, y in [(0, 1), (1, 0), (1, 1), (1, -1)])
    assert len(exact_plane(square_mask)) == 10
    print(json.dumps(dict(planes_per_chart=len(images), charts=len(classes),
                          direct=len(images)*len(classes)-len(exceptions),
                          exceptions=exceptions), indent=2))


if __name__ == '__main__':
    screen()
