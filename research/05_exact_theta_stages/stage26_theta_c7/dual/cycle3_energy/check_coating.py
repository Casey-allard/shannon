"""Exact controls for shared films, erasure resistance and the pair polynomial."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def separators(x, y):
    return sum((a - b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y, strict=True))


def shared_fraction(code):
    n = len(code[0])
    cells = {tuple((x + u) % 7 for x, u in zip(word, offset, strict=True))
             for word in code for offset in product((0, 1), repeat=n)}
    assert len(cells) == len(code) * 2**n
    exterior = 0
    for cell in cells:
        for j, step in product(range(n), (-1, 1)):
            other = cell[:j] + ((cell[j] + step) % 7,) + cell[j + 1:]
            exterior += other not in cells
    return 1 - Fraction(exterior, n * len(cells))


def audit():
    square = [((7*j//10) % 7, (21*j//10) % 7) for j in range(10)]
    counts = Counter(separators(x, y) for x, y in product(square, repeat=2))
    assert counts == {0: 10, 1: 64, 2: 26}
    assert sum(count * Fraction(1, 2)**j for j, count in counts.items()) / 10 == Fraction(97, 20)
    assert shared_fraction(list(product((0, 2, 4), repeat=3))) == Fraction(2, 3)
    parity = [tuple((0, 2, 4)[i] for i in indices)
              for indices in product(range(3), repeat=3) if sum(indices) % 3 == 0]
    assert len(parity) == 9
    assert min(separators(x, y) for x, y in combinations(parity, 2)) == 2
    assert shared_fraction(parity) == 0
    # Signed geometric series in a cyclic shift is an integer inverse up to two.
    inverse = [(-1)**j for j in range(7)]
    assert [inverse[j] + inverse[(j-1) % 7] for j in range(7)] == [2, 0, 0, 0, 0, 0, 0]
    print("The rate-three box shares 2/3 of its cube surface. The 9-word parity code shares zero.")
    print("The ten-word square has separator counts 10, 64, 26 and Z(1/2) = 97/20.")


if __name__ == "__main__":
    audit()
