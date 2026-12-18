"""Recover physical prefix packings from maximal suffix sets on each square."""
from collections import Counter
from functools import cache
from itertools import combinations, product
import json
from pathlib import Path
import random

from check_slack_holonomy import PACK


def close(left, right):
    return all((x-y) % 7 in (0, 1, 6) for x, y in zip(left, right, strict=True))


def independent(words):
    return all(not close(x, y) for x, y in combinations(words, 2))


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def replay(words, axes, seed):
    prefix = list(product(range(7), repeat=2))
    squares = [sum(1 << (7*((i-a) % 7) + (j-b) % 7)
                   for a, b in product(range(2), repeat=2)) for i, j in prefix]
    conflicts = [sum(1 << k for k, other in enumerate(squares) if sq & other) for sq in squares]
    others = [i for i in range(len(words[0])) if i not in axes]
    suffixes = list(product(range(7), repeat=len(others)))
    occupied = [set() for _ in squares]
    for word in words:
        x = tuple(word[i] for i in others)
        placement = 7*word[axes[0]] + word[axes[1]]
        for square in indices(squares[placement]):
            occupied[square].add(x)

    rng = random.Random(seed)
    for occupied_set in occupied:
        assert independent(occupied_set)
        order = suffixes[:]
        rng.shuffle(order)
        for x in order:
            if all(not close(x, y) for y in occupied_set):
                occupied_set.add(x)
        assert all(any(close(x, y) for y in occupied_set) for x in suffixes)

    @cache
    def packing(available):
        if not available:
            return 0
        vertex = max(indices(available), key=lambda v: (available & conflicts[v]).bit_count())
        bit = 1 << vertex
        take = bit | packing(available & ~conflicts[vertex])
        leave = packing(available ^ bit)
        return take if take.bit_count() >= leave.bit_count() else leave

    chosen = []
    holes = 0
    row_defects = [0, 0]
    histogram = Counter()
    for x in suffixes:
        signature = sum(1 << s for s, bag in enumerate(occupied) if x in bag)
        rows = [(signature >> (7*i)) & 127 for i in range(7)]
        columns = [sum(((signature >> (7*i+j)) & 1) << i for i in range(7)) for j in range(7)]
        for direction, lines in enumerate((rows, columns)):
            row_defects[direction] += signature.bit_count() - 2*sum(PACK[line] for line in lines)
        available = sum(1 << r for r, sq in enumerate(squares) if sq & signature == sq)
        placement = packing(available)
        for r in indices(placement):
            chosen.append((*prefix[r], *x))
        loss = signature.bit_count() - 4*placement.bit_count()
        assert loss >= 0
        holes += loss
        histogram[loss] += 1
    volume = sum(map(len, occupied))
    assert volume - holes == 4*len(chosen) and independent(chosen)
    assert len(chosen) >= len(words)
    maximum_suffix = {2: 10, 3: 33}[len(others)]
    bag_deficit = 49*maximum_suffix-volume
    row_only = [bag_deficit + d for d in row_defects]
    assert max(row_only) <= bag_deficit + holes
    return dict(axes=axes, bag_deficit=bag_deficit, row_only_loss=row_only, original=len(words), recovered=len(chosen),
                suffix_volume=volume, uncovered=holes, histogram=dict(sorted(histogram.items())))


def main():
    seeds = Path(__file__).resolve().parents[4] / '02_discovery_stages/stage12/plan_a1_cont_md/seeds'
    reports = []
    for n, size in [(4, 108), (5, 367)]:
        words = [tuple(map(int, line.split())) for line in (seeds/f'seed_d{n}_{size}.txt').read_text().splitlines() if line.strip()]
        assert len(words) == size and independent(words)
        for i, axes in enumerate(combinations(range(n), 2)):
            reports.append(replay(words, axes, 1729+i))
    print(json.dumps(reports, indent=2))


if __name__ == '__main__':
    main()
