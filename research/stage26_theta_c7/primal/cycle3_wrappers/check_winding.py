"""Count aligned cyclic flows on a uniform type shell using integer matrices."""

from collections import Counter
from itertools import permutations
from math import comb


def winding_counts(m):
    counts = {}
    for w in range(-m, m + 1):
        transition = []
        for previous in range(m + 1):
            backward = previous - w
            row = []
            for forward in range(m + 1):
                if backward >= 0 and backward + forward <= m:
                    row.append(comb(m, forward) * comb(m - forward, backward))
                else:
                    row.append(0)
            transition.append(row)
        power = transition
        for _ in range(6):
            power = [[sum(a * b for a, b in zip(row, col))
                      for col in zip(*transition)] for row in power]
        counts[w] = sum(row[i] for i, row in enumerate(power))
    return counts


def verify_small_shell():
    counts = Counter()
    for y in permutations(range(7)):
        delta = [(v - i + 1) % 7 - 1 for i, v in enumerate(y)]
        if max(delta) <= 1:
            counts[sum(delta) // 7] += 1
    assert counts == winding_counts(1) == {-1: 1, 0: 29, 1: 1}


if __name__ == "__main__":
    verify_small_shell()
    for multiplicity in (1, 2, 3, 4, 8):
        counts = winding_counts(multiplicity)
        assert all(value == counts[-w] for w, value in counts.items())
        assert counts[multiplicity] == 1
        print(f"multiplicity {multiplicity}: {counts[0]} zero-winding among {sum(counts.values())}")
