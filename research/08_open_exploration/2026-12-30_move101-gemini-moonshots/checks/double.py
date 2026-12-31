"""Finite controls for DOUBLE.md. Pure integer and set operations."""
from itertools import combinations, product


def near(x, y):
    return (x - y) % 7 in (0, 1, 6)


def adjacent(x, y):
    return x != y and all(map(near, x, y))


def check_labels(d, centers=None):
    words = list(product(range(7), repeat=d))
    if centers is None:
        centers = words
    labels = {
        x: tuple(6 if c == x else int(adjacent(x, c)) for c in centers)
        for x in words
    }
    assert len(set(labels.values())) == len(words)
    for x, y in combinations(words, 2):
        pairs = list(zip(labels[x], labels[y]))
        assert any(not near(i, j) for i, j in pairs) == adjacent(x, y)
        if adjacent(x, y):
            assert all(i == j or i % 2 != j % 2 for i, j in pairs)
        assert not adjacent(x, y) or not adjacent(labels[x], labels[y])


def check_projections():
    alphabet = range(7)
    supports = [set(c) for j in range(1, 8) for c in combinations(alphabet, j)]
    maximum = 0
    for a, b in product(supports, repeat=2):
        if all(near(i, j) for i, j in product(a, b)):
            maximum = max(maximum, sum(i != j for i, j in product(a, b)))
            assert any(all(near(i, j) for i, j in combinations(s, 2))
                       for s in (a, b))
    assert maximum == 2
    assert all(not near(i, j) or not near(2*i, 2*j)
               for i, j in combinations(alphabet, 2))
    assert 5 * 9 < 49 and 5 * 2 > 7


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_projections()
    check_labels(1, [(0,), (2,), (4,), (6,)])
    check_labels(2)
    print("PASS: all support pairs, four stars, depth-two labels, doubling and bases")
