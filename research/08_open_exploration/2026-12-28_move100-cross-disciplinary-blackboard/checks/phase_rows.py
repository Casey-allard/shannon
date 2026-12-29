"""Exact upper bound on two-note phrase substitution, all seven phases."""

from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def edges(row):
    return tuple(row[j - 1] + row[j] for j in range(7))


rows = [r for r in product(range(3), repeat=7) if max(edges(r)) <= 2]
sums = {r: edges(r) for r in rows}
follow = {
    r: [s for s in rows if all(a + b <= 2 for a, b in zip(sums[r], sums[s]))]
    for r in rows
}


def extend(board, budget):
    x = board[-1]
    if len(board) == 7:
        if board[0] in follow[x] and 7 - sum(x) - sum(board[0]) == budget:
            yield board
        return
    for y in follow[x]:
        cost = 7 - sum(x) - sum(y)
        if cost <= budget:
            yield from extend(board + [y], budget - cost)


def candidates():
    for r in product(range(2), repeat=7):
        s = tuple(1 - j for j in r)
        if r == min(v[i:] + v[:i] for v in (r, r[::-1], s, s[::-1]) for i in range(7)):
            yield from extend([r, s], 5)


def survives(board):
    points = [
        (i, j)
        for i, row in enumerate(board)
        for j, count in enumerate(row)
        for _ in range(count)
    ]
    assert len(points) == 22
    neighbors = [
        [
            b
            for b, y in enumerate(points)
            if a != b and all((u - v) % 7 in (0, 1, 6) for u, v in zip(x, y))
        ]
        for a, x in enumerate(points)
    ]
    colors = [{j} if i < 2 else set(range(7)) for i, j in points]
    while True:
        changed = False
        for i, adj in enumerate(neighbors):
            allowed = {(a + d) % 7 for a in colors[i] for d in (-1, 1)}
            for j in adj:
                if colors[j] <= allowed:
                    continue
                colors[j] &= allowed
                if not colors[j]:
                    return False
                changed = True
        if not changed:
            return True


if __name__ == "__main__":
    count = 0
    for board in candidates():
        assert not survives(board)
        count += 1
    assert count == 19539
    print("PASS no 22 labelled pairs among", count, "normalized boards")
    assert 74 * 10**6 < 7 * 3258**2
    assert 74 * 10**6 < 7 * 3259**2 < 75 * 10**6
    from fractions import Fraction
    from itertools import combinations

    witness = "00/10/20/02 15 23 31 36 44 52 64/02 14 22 34 41 46 53 65/50/60"
    words = [
        (a, int(x), int(y))
        for a, row in enumerate(witness.split("/"))
        for x, y in row.split()
    ]
    assert len(words) == 21 and sum(a in (0, 2, 4) for a, _, _ in words) == 10
    for (a, x, y), (b, z, w) in combinations(words, 2):
        assert (
            (a - b) % 7 in (1, 6)
            or (x - z) % 7 in (2, 3, 4, 5)
            or (y - w) % 7 in (2, 3, 4, 5)
        )
    t = Fraction("3.25855")
    assert t**3 > max(6 * t + 15, 9 * t + 5, 33) and t**2 > t + 7
    lo, hi = Fraction("3.26697"), Fraction("3.266975")
    assert lo**3 < 7 * lo + 12 and hi**3 > 7 * hi + 12
    print("PASS joint 21/10 slice and phase-tree thresholds")
