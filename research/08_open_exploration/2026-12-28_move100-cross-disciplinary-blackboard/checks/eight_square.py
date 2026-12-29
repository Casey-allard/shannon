"""Maximum weight using only the eight-group guarantees at two positions."""

from itertools import combinations, product

if not __debug__:
    raise ValueError("Assertions required")


def cost(w):
    return 65 ** sum(i in (2, 6) for i in w)


def separated(u, v):
    return any(
        (x - y) % 8 not in (0, 1, 7) and {x, y} not in ({0, 4}, {2, 6})
        for x, y in zip(u, v, strict=True)
    )


witness = [
    (2, 2),
    (0, 6),
    (2, 5),
    (5, 2),
    (6, 7),
    (0, 3),
    (1, 0),
    (3, 0),
    (5, 4),
    (7, 1),
]
assert all(separated(u, v) for u, v in combinations(witness, 2))
target = sum(map(cost, witness))
assert target == 4490


def check(W, value):
    assert value <= target
    if value + sum(map(cost, W)) <= target:
        return
    for i, u in enumerate(W):
        check([v for v in W[i + 1 :] if separated(u, v)], value + cost(u))


check(sorted(product(range(8), repeat=2), key=cost, reverse=True), 0)
print("PASS", target * 25, "noncore pairs")
