"""Recompute the Gaussian sixth-moment comparator for powers of two archived codes."""

from collections import Counter
from fractions import Fraction
from math import comb


def gaussian_ratios(columns, dimension):
    origin = (0,) * dimension
    counts = Counter({origin: 1})
    for encoded in columns:
        column = tuple(encoded // 7**j % 7 for j in range(dimension))
        extended = Counter()
        for syndrome, count in counts.items():
            for digit in (-1, 0, 1):
                image = tuple((x + digit * y) % 7 for x, y in zip(syndrome, column))
                extended[image] += count
        counts = extended
    total = 3**len(columns)
    space = 7**dimension
    assert counts[origin] == 1 and sum(counts.values()) == total
    frequencies = Counter(counts.values())
    raw = [Fraction(1)]
    for j in range(1, 7):
        power_sum = sum(freq * size**j for size, freq in frequencies.items())
        raw.append(Fraction(power_sum * space**(j-1), total**j))
    assert raw[1] == 1 and raw[6] > raw[2]**3
    for copies in (1, 2, 4, 8):
        second = raw[2]**copies - 1
        sixth = sum((-1)**(6-j) * comb(6,j) * value**copies for j, value in enumerate(raw))
        yield copies, 15 * second**3 / sixth


if __name__ == "__main__":
    # Column encoding in certify_cycle2_theorems.py, using little-endian base 7.
    samples = {
        "[10,6]": (4, [1,7,49,343,73,2232,135,172,1633,480]),
        "[12,7]": (5, [4945,9586,9093,6808,4877,2476,9579,14473,6471,9107,1554,8425]),
    }
    for name, (dimension, columns) in samples.items():
        for copies, ratio in gaussian_ratios(columns, dimension):
            print(f"{name}  copies={copies}  comparator={float(ratio):.8f}")
