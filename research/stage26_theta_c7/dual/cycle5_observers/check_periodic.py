"""Largest quiet cube packing at 9/16 with any nonzero translation period."""
from collections import Counter
from itertools import combinations, product

import numpy as np


def main():
    sites = list(product(range(7), repeat=3))
    weights = np.array([16, 9, 0, 0, 0, 0, 9], dtype=np.int64)
    maxima = Counter()
    witness = None
    for direction in sites[1:]:
        pivot = next(i for i, value in enumerate(direction) if value)
        if direction[pivot] != 1:
            continue
        shifts = np.array(direction) * np.arange(7)[:, None]
        representatives = np.array([x for x in sites if x[pivot] == 0])
        orbits = (representatives[:, None, :] + shifts) % 7
        # Invariance makes one observer per orbit sufficient.
        offsets = (orbits[:, None, :, :] - representatives[None, :, None, :]) % 7
        loads = weights[offsets].prod(axis=-1).sum(axis=-1)
        if loads[0].max() > 4096:
            maxima[0] += 1
            continue
        # Translate a selected orbit to zero. Quietness is hereditary.
        eligible = np.flatnonzero((loads + loads[0]).max(axis=1) <= 4096)
        eligible = eligible[eligible != 0]
        best = 14 if len(eligible) else 7
        for i, j in combinations(eligible, 2):
            residual = 4096 - loads[0] - loads[i] - loads[j]
            if residual.min() < 0:
                continue
            best = 21
            if witness is None:
                witness = direction, [tuple(map(int, representatives[k])) for k in (0, i, j)]
            assert not any(np.all(loads[k] <= residual) for k in eligible if k > j)
        maxima[best] += 1
    assert maxima == {0: 13, 14: 8, 21: 36}
    print('Maximum quiet size by number of period directions:', sorted(maxima.items()))
    print('Three disjoint period orbits:', witness)


if __name__ == '__main__':
    main()
