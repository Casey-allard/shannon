"""Check six dual inequalities for the Hamming-weight theta-kernel ansatz."""

from fractions import Fraction
from itertools import product
from math import comb


def dual_step(k):
    # Right multiplication of a row character by A in each length-three block.
    output = []
    for i in (0, 3):
        a, b, c = k[i:i+3]
        output.extend((b, (4*b+c) % 7, (2*a+5*b+3*c) % 7))
    return tuple(output)


def main():
    witnesses = [
        ((1, 1, 1, 2, 3, 3), Fraction(1552, 261)),
        ((1, 3, 0, 1, 5, 0), Fraction(204, 29)),
        ((0, 1, 1, 1, 3, 1), Fraction(5, 6)),
        ((0, 1, 4, 2, 6, 5), Fraction(1199, 174)),
        ((0, 1, 2, 2, 5, 2), Fraction(1751, 174)),
        ((0, 1, 0, 2, 4, 0), Fraction(523, 522)),
    ]
    dual_sum = [Fraction(0)] * 6
    for k, multiplier in witnesses:
        assert multiplier > 0
        second = dual_step(k)
        third = dual_step(second)
        assert dual_step(third) == tuple(2*i % 7 for i in k)
        rows = [0] * 6
        for d in product((-1, 0, 1), repeat=6):
            weight = sum(i != 0 for i in d)
            if weight:
                for u in (k, second, third):
                    phase = sum(a*b for a, b in zip(u, d)) % 7
                    rows[weight-1] += 6 if phase == 0 else -1
        assert all(value % 2 == 0 for value in rows)
        for j, value in enumerate(rows):
            dual_sum[j] += multiplier * (value // 2)
    dc = [3 * comb(6, j) * 2**j for j in range(1, 7)]
    assert dual_sum == [-v for v in dc]
    dc_limit = 1 + 3*sum(weight for _, weight in witnesses)
    assert dc_limit == Fraction(2793, 29)
    assert 7**6/dc_limit == Fraction(69629, 57)
    print("Six Fourier inequalities force theta-kernel objective >= 69629/57.")


if __name__ == "__main__":
    main()
