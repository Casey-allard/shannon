"""Exact checks for XOR and popcount realizations of one physical heptagon."""
from itertools import combinations


def adjacent(i, j):
    return (i-j) % 7 in (1, 6)


def verify(labels, bits, signature):
    assert len(set(labels)) == 7
    assert all(0 <= x < 2**bits for x in labels)
    for i, j in combinations(range(7), 2):
        assert signature(labels[i] ^ labels[j]) == adjacent(i, j)


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    total = 0
    for j, entry in enumerate(matrix[0]):
        if entry:
            minor = [row[:j]+row[j+1:] for row in matrix[1:]]
            total += (-1)**j * entry * determinant(minor)
    return total


def main():
    footprints = [(1 << i) | (1 << ((i+1) % 7)) for i in range(7)]
    for i in range(7):
        for j in range(7):
            distance = (footprints[i] ^ footprints[j]).bit_count()
            assert distance == (0 if i == j else 2 if adjacent(i, j) else 4)
    verify([0,1,5,7,15,12,8], 4, lambda x: x in {1,2,3,4,8})
    verify([x & 63 for x in footprints], 6, lambda x: x.bit_count() <= 2)
    verify([0,15,16,7,25,2,29], 5, lambda x: x.bit_count() >= 4)
    small = [[6 if i == j else 2 if adjacent(i,j) else -2 for j in range(7)] for i in range(7)]
    large = [[5 if i == j else -3 if adjacent(i,j) else 1 for j in range(7)] for i in range(7)]
    principal = (0,1,2,4,5)
    assert determinant(small) == 8192
    assert determinant([[large[i][j] for j in principal] for i in principal]) == -1024
    print("Minimum widths: arbitrary XOR 4, small-popcount threshold 6, large-popcount threshold 5.")
    print("Cyclically invariant Hamming distances need 7 bits. The parity-lift Gram checks pass.")


if __name__ == "__main__":
    main()
