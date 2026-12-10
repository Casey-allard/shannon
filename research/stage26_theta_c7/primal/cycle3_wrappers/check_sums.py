"""Exact cardinality bounds for one or two allowed seven-letter sums."""

from collections import Counter
from fractions import Fraction
from itertools import product


def main():
    weight = Fraction(5_549_581, 10_000_000)
    assert Fraction(1, 2) < weight < Fraction(3, 5)
    assert 1 - weight - 2 * weight**2 + weight**3 > 0
    shells = [Counter() for _ in range(7)]
    for delta in product((-1, 0, 1), repeat=7):
        shells[sum(delta) % 7][7 - delta.count(0)] += 1
    assert shells[0] == {0: 1, 2: 42, 4: 210, 6: 140, 7: 2}
    sums = [sum(count * weight**order for order, count in shell.items())
            for shell in shells]
    expected = (3097, 3284, 3794, 4327)
    assert 2 * sums[1] >= sums[0] + sums[2]
    for spacing in range(4):
        cap = 2 * 7**6 / (sums[0] + sums[spacing])
        assert int(cap) == expected[spacing]
        print(f"sum spacing {spacing}: upper {int(cap)}; real bound {float(cap):.9f}")
    cell_counts = Counter(sum(bits) % 7 for bits in product((0, 1), repeat=7))
    assert cell_counts[3] == 35 and 7**6 // cell_counts[3] == 3361
    benchmark = Fraction("3.258840750512030026069398059684")
    assert 3903 < benchmark**7 < 3904
    def required_mass(smaller):
        larger = 3904 - smaller
        return sums[0] * (smaller**2 + larger**2) + 2 * sums[3] * smaller * larger
    assert required_mass(931) > 3904 * 7**6 >= required_mass(932)
    rows = [Fraction(1)] + [Fraction(0)] * 6
    for width in range(1, 15):
        rows = [rows[i] + weight * (rows[(i - 1) % 7] + rows[(i + 1) % 7])
                for i in range(7)]
        real_cap = 7 ** (width - 1) / rows[0]
        assert (real_cap < benchmark**width) == (width <= 10)
        if width in (7, 10, 11, 14):
            print(f"one sum across {width} uses: root upper {float(real_cap)**(1/width):.9f}")


if __name__ == "__main__":
    main()
