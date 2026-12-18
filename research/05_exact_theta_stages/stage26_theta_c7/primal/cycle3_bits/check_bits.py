"""Physical separation by bit planes, XOR and population counts."""

from itertools import combinations, permutations, product
from pathlib import Path


def footprint(letter):
    return (1 << letter) | (1 << ((letter + 1) % 7))


def encode(word):
    mask = (1 << len(word)) - 1
    a, b, c = (sum(((letter >> k) & 1) << j for j, letter in enumerate(word))
               for k in range(3))
    # Across all coordinates, add one and send the letter 6 to 0.
    ordinary = mask & ~(b & c)
    successor = (ordinary & ~a, ordinary & (a ^ b), ordinary & (c ^ (a & b)))
    return (a, b, c), successor


def unequal(left, right):
    return (left[0] ^ right[0]) | (left[1] ^ right[1]) | (left[2] ^ right[2])


def separating_mask(left, right):
    a, next_a = left
    b, next_b = right
    return unequal(a, b) & unequal(a, next_b) & unequal(next_a, b)


def check_operators():
    for a, b in product(range(7), repeat=2):
        d = min((a - b) % 7, (b - a) % 7)
        assert (footprint(a) ^ footprint(b)).bit_count() == 2 * min(d, 2)
        assert separating_mask(encode((a,)), encode((b,))) == int(d > 1)
    reference = encode((0, 0))
    assert separating_mask(reference, encode((2, 0))) == 1
    assert separating_mask(reference, encode((1, 1))) == 0


def check_local_tables():
    hist = [0] * 4
    for perm in permutations(range(1, 7)):
        table = (0, *perm, 0)
        good = [d for d in range(1, 8)
                if all((table[a] - table[a ^ d]) % 7 in (2, 3, 4, 5) for a in range(8))]
        assert any(all((ell & d).bit_count() % 2 for d in good) for ell in range(1, 8))
        hist[len(good)] += 1
    assert hist == [96, 336, 240, 48]
    square = [(0, 0), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (5, 2), (6, 4)]
    points = [encode(word) for word in square]
    assert all(separating_mask(a, b) for a, b in combinations(points, 2))
    assert separating_mask(points[0], points[2]) == 1
    assert separating_mask(points[1], points[3]) == 2
    print("720 folded cube tables and all 28 pairs in the three-bit, two-use code verified.")


def replay_words():
    source = Path(__file__).resolve().parents[1] / "cycle3_wrappers" / "coset_3430.txt"
    rows = [tuple(map(int, line.split())) for line in source.read_text().splitlines()]
    assert len(rows) == len(set(rows)) == 3430
    assert all(len(row) == 7 and all(0 <= x < 7 for x in row) for row in rows)
    for axis in range(7):
        assert len({row[:axis] + row[axis+1:] for row in rows}) == len(rows)
    hist = [0] * 8
    for a, b in combinations(map(encode, rows), 2):
        hist[separating_mask(a, b).bit_count()] += 1
    assert hist[0] == 0 and sum(hist) == len(rows) * (len(rows) - 1) // 2
    print("Distinct pair counts by number of separating coordinates:", hist)


if __name__ == "__main__":
    check_operators()
    check_local_tables()
    replay_words()
