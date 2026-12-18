"""Small exact Fourier interpolation checks for the optimal theta diagonals."""

from itertools import combinations_with_replacement, product


PRIME = 29
ROOT = 16
assert pow(ROOT, 7, PRIME) == 1 and ROOT != 1
POWERS = [pow(ROOT, j, PRIME) for j in range(7)]


def rank(rows):
    pivots = {}
    for row in rows:
        row = row.copy()
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                inv = pow(row[j], -1, PRIME)
                pivots[j] = [v * inv % PRIME for v in row]
                break
            factor = row[j]
            row = [(a - factor * b) % PRIME for a, b in zip(row, pivots[j])]
    return len(pivots)


def is_allowed(k):
    return not any(k) or any(a in (3, 4) for a in k)


def matrix(shift):
    width = len(shift)
    columns = [k for k in product(range(7), repeat=width)
               if is_allowed(k) and is_allowed(tuple((a-b) % 7 for a, b in zip(k, shift)))]
    displacements = list(product((0, 1, -1), repeat=width))
    return [[POWERS[sum(x*y for x, y in zip(d, k)) % 7] for k in columns] for d in displacements]


def main():
    # Reflection and permutation of the physical axes reduce the list of systems.
    for width in (2, 3):
        for shift in combinations_with_replacement((1, 2, 3), width):
            if 3 in shift:
                rows = matrix(shift)
                assert rank(rows) == 3**width
                print("shift", shift, "rank", len(rows), "columns", len(rows[0]))
    singleton = matrix((3,))
    assert len(singleton[0]) == 2 and rank(singleton[1:]) == 2
    assert [7**n - 5**n - 2*n for n in (1, 2, 3)] == [0, 20, 212]


if __name__ == "__main__":
    main()
