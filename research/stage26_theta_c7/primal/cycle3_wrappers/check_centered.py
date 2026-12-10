"""Replay the centered ternary payload construction and its clique bound."""

from collections import Counter
from itertools import combinations, product


def confusable(left, right):
    return all((x - y) % 7 in (0, 1, 6) for x, y in zip(left, right, strict=True))


def endpoint_clique(payload, endpoint):
    return all(x in (0, sign) for x, sign in zip(payload, endpoint, strict=True))


def verify_wrapped_code(width):
    payloads = list(product((-1, 0, 1), repeat=width))
    endpoints = list(product((-1, 1), repeat=width))
    code = []
    for word in payloads:
        zeros = [axis for axis, value in enumerate(word) if value == 0]
        if not zeros:
            code.append((*word, 0))
        elif zeros == [0]:
            code.append((*word, 2))
        elif zeros == [1]:
            code.append((*word, 4))

    assert all(not confusable(a, b) for a, b in combinations(code, 2))
    assert len({word[:-1] for word in code}) == len(code) == 2 ** (width + 1)
    for word in payloads:
        hits = sum(endpoint_clique(word, sign) for sign in endpoints)
        assert hits == 2 ** word.count(0)
    for sign in endpoints:
        checks = [w[-1] for w in code if endpoint_clique(w[:-1], sign)]
        assert sorted(checks) == [0, 2, 4]
    capacity = 3 * len(endpoints)
    assert sum(2 ** w[:-1].count(0) for w in code) == capacity
    assert len(code) == (capacity + len(endpoints)) // 2
    print(f"{width}+1: {len(code)} messages, {len(code)*(len(code)-1)//2} separated pairs")


def verify_cube_projection():
    # Triple the orthogonal projection onto the plane perpendicular to (1,1,1).
    def project(bits):
        return tuple(3 * bit - sum(bits) for bit in bits)

    corners = list(product((0, 1), repeat=3))
    counts = Counter(project(x) for x in corners)
    assert counts.pop((0, 0, 0)) == 2 and len(counts) == 6
    for point, count in counts.items():
        assert count == 1 and sum(x * x for x in point) == 6
        squared_distances = sorted(sum((a - b) ** 2 for a, b in zip(point, other))
                                   for other in counts)
        assert squared_distances == [0, 6, 6, 18, 18, 24]
    print("cube viewed along its body diagonal: six hexagon vertices and a double center")


if __name__ == "__main__":
    triples = list(combinations(range(7), 3))
    assert any(not any(confusable((a,), (b,)) for a, b in combinations(s, 2)) for s in triples)
    assert all(any(confusable((a,), (b,)) for a, b in combinations(s, 2))
               for s in combinations(range(7), 4))
    verify_cube_projection()
    for width in (2, 3, 4, 5, 6):
        verify_wrapped_code(width)
