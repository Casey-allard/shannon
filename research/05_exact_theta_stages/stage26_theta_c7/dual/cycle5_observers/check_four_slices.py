"""Four consecutive four-word slices are impossible at observer weight 9/16.

This test considers four consecutive observer/data positions in one physical
coordinate. Contributions from other slices are nonnegative and may be dropped.
Run with Python 3 and NumPy.
"""
from itertools import combinations, product
from math import comb

import numpy as np


def square_data():
    sites = np.array(list(product(range(7), repeat=2)), dtype=np.int16)
    delta = (sites[:, None, :] - sites[None, :, :]) % 7
    distance = np.minimum(delta, 7 - delta)
    weight = np.array([16, 9, 0, 0], dtype=np.int16)
    return sites, np.prod(weight[distance], axis=2, dtype=np.int16)


def enumerate_slices(square_weight):
    words = np.array(list(combinations(range(49), 4)), dtype=np.int16)
    assert len(words) == comb(49, 4)
    # A single slice contributes 16 times its two-coordinate observer vector.
    # Already at this stage, every center is among the 49 tested observers.
    quiet_groups, load_groups = [], []
    for offset in range(0, len(words), 4096):
        group = words[offset:offset + 4096]
        load = square_weight[group].sum(axis=1, dtype=np.int16)
        quiet = load.max(axis=1) <= 256
        quiet_groups.append(group[quiet])
        load_groups.append(load[quiet])
    return np.concatenate(quiet_groups), np.concatenate(load_groups)


def symmetries(sites, bits):
    images = []
    for sx, sy, dx, dy, swap in product((1, -1), (1, -1), range(7), range(7), (False, True)):
        x, y = (sx * sites[:, 0] + dx) % 7, (sy * sites[:, 1] + dy) % 7
        images.append(bits[7 * y + x if swap else 7 * x + y])
    return np.asarray(images)


def main():
    sites, weight = square_data()
    words, loads = enumerate_slices(weight)
    bits = np.left_shift(np.uint64(1), np.arange(49, dtype=np.uint64))
    masks = bits[words].sum(axis=1)
    transforms = symmetries(sites, bits)
    assert len(words) == 29_596
    seen = set()
    representatives = []
    for i, mask in enumerate(masks):
        if int(mask) in seen:
            continue
        representatives.append(i)
        seen.update(map(int, transforms[:, words[i]].sum(axis=1)))
    assert seen == set(map(int, masks)) and len(representatives) == 94

    # A section containing a center forbids any physically confusable word
    # in its adjacent section. Test both center planes for the remaining pairs.
    neighbor_count = 0
    triples = []
    for mid in representatives:
        excluded = bits[loads[mid] > 0].sum()
        candidates = np.flatnonzero((masks & excluded) == 0)
        remaining = loads[candidates]
        neighbors = candidates[
            ((16 * loads[mid] + 9 * remaining).max(axis=1) <= 4096)
            & ((9 * loads[mid] + 16 * remaining).max(axis=1) <= 4096)
        ]
        neighbor_count += len(neighbors)
        for left in neighbors:
            full_middle = 9 * loads[left] + 16 * loads[mid] + 9 * loads[neighbors]
            for right in neighbors[full_middle.max(axis=1) <= 4096]:
                triples.append((left, mid, right))
    assert neighbor_count == 902 and len(triples) == 8

    # Compare actual oriented pairs after expanding all middle symmetries.
    # A four-slice chain would have two triples with the same overlap pair.
    transitions = set()
    for left, mid, right in triples:
        images = [transforms[:, words[i]].sum(axis=1).tolist() for i in (left, mid, right)]
        transitions.update(zip(*images))
    incoming = {(mid, right) for _, mid, right in transitions}
    outgoing = {(left, mid) for left, mid, _ in transitions}
    assert len(transitions) == len(incoming) == len(outgoing) == 2352
    assert incoming.isdisjoint(outgoing)
    print("29,596 individual four-word slices in 94 physical symmetry classes.")
    print("902 representative neighbors, 8 representative triples, 2,352 oriented triples.")
    print("No two legal triples overlap on two slices. Four consecutive fours are impossible.")


if __name__ == "__main__":
    main()
