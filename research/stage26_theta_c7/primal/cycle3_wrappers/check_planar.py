"""Classify linear four-dimensional codes inside the seven-way checksum."""

from collections import Counter
from itertools import combinations, permutations, product


def add(a, b):
    return 7 * ((a // 7 + b // 7) % 7) + (a + b) % 7


def anchored_planes():
    anchor = (0, 1, 7)
    remaining = [a for a in range(49) if a not in anchor]

    def grow(points, pairs, triples, start):
        if len(points) == 7:
            total = 0
            for a in points:
                total = add(total, a)
            if total:
                yield points
            return
        for i in range(start, len(remaining)):
            a = remaining[i]
            new_pairs = {add(a, b) for b in points}
            new_triples = {add(a, p) for p in pairs}
            if pairs.isdisjoint(new_pairs) and triples.isdisjoint(new_triples):
                yield from grow((*points, a), pairs | new_pairs, triples | new_triples, i + 1)

    pairs = {add(a, b) for a, b in combinations(anchor, 2)}
    yield from grow(anchor, pairs, {8}, 0)


def canonical(points):
    coords = [divmod(p, 7) for p in points]
    images = set()
    for (x, y), (x1, y1), (x2, y2) in permutations(coords, 3):
        a, b, c, d = x1 - x, y1 - y, x2 - x, y2 - y
        determinant = (a * d - b * c) % 7
        if not determinant:
            continue
        inv = pow(determinant, -1, 7)
        image = []
        for u, v in coords:
            first = inv * (d * (u - x) - c * (v - y)) % 7
            second = inv * (a * (v - y) - b * (u - x)) % 7
            image.append(7 * first + second)
        images.add(tuple(sorted(image)))
    return min(images)


def verify_physical_kernel(points):
    rows = [(1,) * 7, tuple(p // 7 for p in points), tuple(p % 7 for p in points)]
    for delta in product((-1, 0, 1), repeat=7):
        if any(delta):
            assert any(sum(x * y for x, y in zip(row, delta)) % 7 for row in rows)


if __name__ == "__main__":
    counts = Counter(canonical(shape) for shape in anchored_planes())
    expected = {
        (0, 1, 2, 7, 10, 19, 31): 186,
        (0, 1, 2, 4, 7, 14, 29): 174,
        (0, 1, 2, 4, 7, 15, 29): 174,
        (0, 1, 2, 4, 7, 15, 31): 60,
    }
    assert counts == expected
    for points in sorted(counts):
        verify_physical_kernel(points)
        print(points, counts[points])
