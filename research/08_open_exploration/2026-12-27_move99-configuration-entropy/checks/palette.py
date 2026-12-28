"""Exact two-sided guess, palette assignment, and odd-cycle checks for PALETTE.md."""

from itertools import combinations, product


def guess(x, y):
    # Left guesses y, right guesses (x[1], 1-x[0]).
    for side, a, b in ((0, x, y), (1, y, (x[1], 1 - x[0]))):
        for i in range(2):
            if a[i] == b[i]:
                return side, i
    raise AssertionError((x, y))


def palettes(t):
    chosen = []
    for subset in combinations(range(3*t), t):
        p = frozenset(subset)
        if all(len(p - q) >= 2 for q in chosen):
            chosen.append(p)
    return chosen


def build(t):
    # Stage two uses all balanced binary strings. A distinct first symbol
    # already determines the other endpoint there, so one guess suffices.
    result = []
    for p in palettes(t):
        for ones in combinations(sorted(set(range(3*t)) - p), t):
            w = tuple(2 if i in p else int(i in ones) for i in range(3*t))
            assert all(w.count(j) == t for j in range(3))
            result.append((p, w))
    return result


def position(left, right):
    p, u = left
    q, v = right
    if p == q:
        return next(i for i in range(len(u)) if u[i] != v[i])
    a, b = sorted(q - p)[:2], sorted(p - q)[:2]
    side, j = guess(tuple(u[i] for i in a), tuple(v[i] for i in b))
    return (a, b)[side][j]


def check(base):
    words = build(3)
    n = len(base[0])
    expanded = [sum((base[a] for a in w), ()) for _, w in words]
    assert len(set(expanded)) == len(words)
    graphs = [[set() for _ in words] for _ in range(9*n)]
    for i, j in combinations(range(len(words)), 2):
        c = position(words[i], words[j])
        a, b = words[i][1][c], words[j][1][c]
        assert a != b
        tau = next(h for h in range(n) if (base[a][h]-base[b][h]) % 7 in (2, 3, 4, 5))
        d = n*c + tau
        assert (expanded[i][d] - expanded[j][d]) % 7 in (2, 3, 4, 5)
        assert graphs[d][i].isdisjoint(graphs[d][j])
        graphs[d][i].add(j)
        graphs[d][j].add(i)
    assert sum(len(row) for g in graphs for row in g) == len(words)*(len(words)-1)
    return len(words), sum(any(g) for g in graphs)


if __name__ == "__main__":
    for bits in product(range(2), repeat=4):
        guess(bits[:2], bits[2:])
    size, used = check(((0,), (2,), (4,)))
    other, more = check(((0, 0), (2, 0), (0, 2)))
    assert size == other and more > used
    print(f"PASS palette: {size} words, all pairs covered, {used} and {more} triangle-free axes used")
