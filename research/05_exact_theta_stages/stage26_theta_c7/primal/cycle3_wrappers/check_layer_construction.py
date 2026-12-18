"""Construct and check 3,024 words on the modular sum layers zero and three."""

from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np


REPO = Path(__file__).resolve().parents[5]


def triple_layer_cap():
    masks = [m for m in range(128) if not (m & (m >> 1) or m & 1 and m & 64)]
    # In row x+1, the forbidden y' from y in row x are y and y-1:
    # increments (1,0,-1) and (1,-1,0) are the two possible conflicts.
    next_rows = {a: [b for b in masks if not b & (a | (a >> 1) | ((a & 1) << 6))]
                 for a in masks}
    @cache
    def largest(first, last, remaining):
        if remaining == 0:
            return 0 if first in next_rows[last] else -100
        return max(b.bit_count() + largest(first, b, remaining - 1) for b in next_rows[last])
    return max(a.bit_count() + largest(a, a, 6) for a in masks)


def main():
    assert triple_layer_cap() == 14
    endpoint = Fraction(5549581, 10**7)
    assert (7 / (1 + 2 * endpoint))**4 < 122
    assert 121 * 28 == 3388
    four = np.loadtxt(REPO / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", dtype=int)
    assert len(four) == 108
    words = []
    for u in four:
        base_sum = sum(u)
        for layer, intercept in ((0, 0), (0, 2), (3, 1), (3, 3)):
            for x in range(7):
                y = (3 * x + intercept) % 7
                z = (layer - base_sum - x - y) % 7
                words.append((*u, x, y, z))
    words = np.array(words)
    assert len(words) == 3024 and len(np.unique(words, axis=0)) == 3024
    assert set(words.sum(axis=1) % 7) == {0, 3}

    offsets = np.array(list(product((-1, 0, 1), repeat=7)))
    powers = 7 ** np.arange(6, -1, -1)
    covered = np.zeros(7**7, dtype=bool)
    for w in words:
        assert not covered[w @ powers]
        addresses = ((w + offsets) % 7) @ powers
        covered[addresses] = True
    sums = np.indices((7,) * 7).sum(axis=0).ravel() % 7
    allowed = (sums == 0) | (sums == 3)
    assert int(allowed.sum()) == 235298 and np.all(covered[allowed])
    print("triple-layer independence number 14; both layers together attain 28")
    print("3024 distinct independent physical words with sums 0 or 3")
    print("all 235298 admissible physical centers already covered by a conflict")


if __name__ == "__main__":
    main()
