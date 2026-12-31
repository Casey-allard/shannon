"""Small integer checks of coupling and soft-count ingredients."""
from fractions import Fraction
from itertools import product


def coupling():
    weights = (0, 7, 2, 4, 5, 3, 7)
    total = sum(weights)
    hard = (0, 1, 6)
    k = len(hard)
    cells = [[min(x, y) if (j-i) % 7 in hard else 0
              for j, y in enumerate(weights)] for i, x in enumerate(weights)]
    kept = sum(map(sum, cells))
    twice_tv = sum(abs(7*x-total) for x in weights)
    assert 7 * (total*k-kept) <= k * twice_tv
    for i, row in enumerate(cells):
        assert sum(row) <= weights[i] * k
        row[i] += weights[i] * k - sum(row)
    assert list(map(sum, cells)) == [x*k for x in weights]
    assert cells == list(map(list, zip(*cells)))
    print("retained", Fraction(kept, k * total))


def line_counts():
    # All distinct two-dimensional planes in F7^3 as kernels.
    words = list(product(range(7), repeat=3))
    normals = [x for x in words if next((i for i in x if i), 0) == 1]
    vectors = [x for x in product((0, 1, -1), repeat=3) if any(x)]
    hits = [{v for v in vectors if sum(a*b for a, b in zip(v, x)) % 7 == 0}
            for x in normals]
    assert len(hits) == 57
    assert all(sum(v in h for h in hits) == 8 for v in vectors)
    for v, w in product(vectors, repeat=2):
        expected = 8 if v == w or v == tuple(-x for x in w) else 1
        assert sum(v in h and w in h for h in hits) == expected
    u = Fraction(5, 9)
    soft_sum = sum(u**sum(map(abs, v)) for h in hits for v in h)
    assert soft_sum == 8*((1+2*u)**3-1)
    print("planes", len(hits), "nonzero hard counts", sorted(set(map(len, hits))))


if __name__ == "__main__":
    coupling()
    line_counts()
