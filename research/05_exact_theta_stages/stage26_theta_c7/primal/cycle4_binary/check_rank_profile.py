"""Integer address-rank requirements for a full twelve-bit, seven-use encoder."""

from fractions import Fraction


def capacity_after_summation(b, k):
    for _ in range(b):
        k = (7*k)//2
    return k


def forced_suffix_size(b, d):
    k = 0
    while capacity_after_summation(b, k) < 2**d:
        k += 1
    return k * 2**(12-d)


def main():
    # The rational Lovasz handle from cycle3_bounds gives the six-use upper 1333.
    edge = Fraction(5549581, 10**7)
    assert (Fraction(7) / (1+2*edge))**6 < 1334
    suffix_upper = (1, 3, 10, 33, 114, 399, 1333)
    minimum = [next(d for d in range(13) if forced_suffix_size(b,d) <= suffix_upper[7-b])
               for b in range(1,7)]
    assert minimum == [4,5,8,8,10,12]
    assert [forced_suffix_size(3,d) for d in (7,8,9)] == [128,112,96]
    assert capacity_after_summation(3,6) == 255
    print("Joint binary rank minima for blocks of 1 through 6 coordinates:", minimum)
    print("A rank-eight triple forces a four-coordinate independent section of size 112.")


if __name__ == "__main__":
    main()
