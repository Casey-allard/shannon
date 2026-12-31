"""Exact tests of ingredients of the sliding-window proof."""
from collections import Counter
from itertools import product


def check_guards():
    for s in range(3, 19):
        r = s * s
        guards = {i: 0 for i in range(s)}
        guards.update({i: 2 for i in range(s, r, s)})
        assert len(guards) == 2*s - 1
        for shift in range(1, r):
            assert any(guards.get((i+shift) % r, a) != a
                       for i, a in guards.items())


def check_periods():
    for h in range(2, 7):
        continuations = {}
        for p in range(1, h):
            for base in product(range(4), repeat=p):
                x = tuple(base[i % p] for i in range(2*h))
                assert continuations.setdefault(x[:-1], x[-1]) == x[-1]


def check_paths():
    # Width two. Count input extensions and independently count paths.
    letters = range(4)

    def color(a, b):
        return (a*b + a + 3*b) % 7

    def near(a, b):
        return (a-b) % 7 in (0, 1, 6)

    pairs = list(product(letters, repeat=2))
    weights = Counter(pairs)
    for n in range(1, 5):
        weights = {q: sum(weights[p] for p in pairs
                          if near(color(p[0], q[0]), color(p[1], q[1])))
                   for q in pairs}
        outputs = [(x[:-1], tuple(map(color, x, x[1:])))
                   for x in product(letters, repeat=n+1)]
        counts = Counter((x, y) for x, u in outputs for y, v in outputs
                         if all(map(near, u, v)))
        assert sum(counts.values()) == sum(weights.values())
        assert max(counts.values()) <= 16
        if n == 1:
            assert len(counts) * 3 >= 16
        print(n, len(counts), sum(weights.values()))


if __name__ == "__main__":
    check_guards()
    check_periods()
    check_paths()
