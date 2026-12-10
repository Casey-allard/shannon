"""Exact small checks for the observer and endpoint inequalities in this directory."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial


def separator_count(left, right):
    return sum((x-y) % 7 in (2, 3, 4, 5) for x, y in zip(left, right, strict=True))


def weight(left, observer, a):
    if separator_count(left, observer):
        return 0
    return a ** sum(x != y for x, y in zip(left, observer, strict=True))


def seven_word_sign_cube():
    corners = list(product((-1, 1), repeat=3))
    face_words = []
    for word in product((-1, 0, 1), repeat=3):
        mask = sum(1 << i for i, vertex in enumerate(corners)
                   if all(x == 0 or x == y for x, y in zip(word, vertex)))
        if mask.bit_count() <= 2:  # Seven disjoint faces use at least seven corners.
            face_words.append((mask, word))

    profiles = Counter()
    for family in combinations(face_words, 7):
        occupied = 0
        for mask, _ in family:
            if occupied & mask:
                break
            occupied |= mask
        else:
            counts = Counter(separator_count(left[1], right[1])
                             for left, right in combinations(family, 2))
            profiles[tuple(counts[i] for i in (1, 2, 3))] += 1
    assert profiles == {(9, 9, 3): 8, (11, 8, 2): 12}


def main():
    seven_word_sign_cube()
    lower, upper = Fraction(11, 20), Fraction(14, 25)
    triple = ((1, 0, 0), (6, 1, 0), (6, 6, 1))
    origin = (0, 0, 0)
    assert sum(weight(x, origin, lower) for x in triple) > 1
    for pair in combinations(triple, 2):
        assert separator_count(*pair) >= 1
        assert max(sum(weight(x, y, upper) for x in pair)
                   for y in product(range(7), repeat=3)) == 1

    parity = [w for w in product((1, 6), repeat=7) if w.count(6) % 2 == 0]
    assert len(parity) == 64
    assert min(separator_count(*pair) for pair in combinations(parity, 2)) == 2
    c_lo, c_hi = Fraction(9, 10), Fraction(901, 1000)
    def polynomial(c):
        return 8*c**3-4*c**2-4*c+1
    assert polynomial(c_lo) < 0 < polynomial(c_hi)
    assert 2*c_lo**6 > 1 > 2*c_hi**7
    assert 64*(1/(2*c_hi))**7 > 1

    q = Fraction(51, 56)
    assert 7*q**22 < 1 and 256*q**64 < 1
    assert sum(Fraction(25, 8)**j/factorial(j) for j in range(8)) > 22
    print('Verified all 20 families of seven jointly visible cube words.')
    print('Checked the 3-word witness at all 343 observers, the 64-word parity witness,')
    print('the six/seven threshold, and the finite-exponent rate example at c = 200.')


if __name__ == '__main__':
    main()
