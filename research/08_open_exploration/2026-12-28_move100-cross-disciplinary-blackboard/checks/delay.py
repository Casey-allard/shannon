"""Check delayed pentagon markers independently by a product automaton."""

from itertools import product


def near(a, b):
    return (a - b) % 5 in (0, 1, 4)


def collision(heavy, edges):
    moves = list(edges) + [(i, i, h) for i, h in enumerate(heavy)]
    queue = [(i, i, False) for i in range(len(heavy))]
    seen = {p: ((), ()) for p in queue}
    for i, j, diverged in queue:
        x, y = seen[i, j, diverged]
        if i == j and diverged:
            return x, y
        for k, (a, b, m) in enumerate(moves):
            if a != i:
                continue
            for l, (c, d, n) in enumerate(moves):
                if c != j or not near(m, n):
                    continue
                p = b, d, diverged or k != l
                if p not in seen:
                    queue.append(p)
                    seen[p] = x + (m,), y + (n,)
    return None


def check():
    for m, n, h, g in product((0, 1, 4), (0, 1, 4), (2, 3), (2, 3)):
        if not near(m, h):
            assert near(m, n) or near(n, h)
            if not near(n, g) and not near(m, n):
                assert near(m, g) and near(n, h)
    # The two paths 440 and 410 permit arbitrary waits in isolation.
    edges = [(0, 1, 4), (1, 2, 4), (2, 5, 0), (0, 3, 4), (3, 4, 1), (4, 5, 0)]
    h = (2, 3, 2, 2, 3, 2)
    assert collision(h, edges) is None
    x, y = collision(h[:-1], [(i, j % 5, m) for i, j, m in edges])
    assert x != y and len(x) == len(y) and all(map(near, x, y))
    print("repeat collision", x, y)
    assert collision([2], [(0, 0, 0)]) is None
    assert collision([2], [(0, 0, 0)] * 2)
    # Every two-vertex strongly connected branching graph has a two-cycle
    # and either a self-edge or a second parallel edge, up to renaming.
    count = 0
    for a, b, c, h, g, j in product(*([(0, 1, 4)] * 3 + [(2, 3)] * 2 + [(0, 1)])):
        assert collision([h, g], [(0, 1, a), (1, 0, b), (0, j, c)])
        count += 1
    print(count, "two-state branching cases rejected")


if __name__ == "__main__":
    check()
