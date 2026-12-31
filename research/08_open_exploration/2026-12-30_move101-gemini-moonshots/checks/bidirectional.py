"""Finite controls for the two sweeps and reverse-tree matching lemma."""
from fractions import Fraction
from itertools import combinations, product


def separated(a, b, q):
    return (a - b) % q not in (0, 1, q - 1)


def grid(q, pools, forward, reverse):
    # Three columns, three layers, one letter per block.
    k = len(pools)
    index = {x: i for i, pool in enumerate(pools) for x in pool}
    s = len(pools[0])
    assert len(index) == k*s
    for pool in pools:
        assert len(pool) == s
        assert all(separated(a, b, q) for a, b in combinations(pool, 2))
    seen = set()
    classes = {}
    for choices in product(range(s), repeat=9):
        a = []
        for j in range(3):
            row = []
            for i in range(3):
                t = 0
                if j:
                    if i < 2:
                        t += forward(a[-1][i+1])
                    if i:
                        t += reverse(a[-1][i-1])
                row.append(pools[t % k][choices[3*j+i]])
            a.append(tuple(row))
        w = tuple(a)
        assert w not in seen
        seen.add(w)
        for j in range(2):
            for i in (1, 2):
                left = reverse(a[j][i-2]) if i == 2 else 0
                assert (index[a[j+1][i-1]] - left) % k == forward(a[j][i])
            for i in (0, 1):
                right = forward(a[j][i+2]) if i == 0 else 0
                assert (index[a[j+1][i+1]] - right) % k == reverse(a[j][i])
        boundary = (tuple(forward(r[0]) for r in a[:2]),
                    tuple(reverse(r[2]) for r in a[:2]),
                    tuple((forward(x), reverse(x)) for x in a[2]))
        classes.setdefault(boundary, []).append(w)
    assert len(seen) == s**9
    largest = max(classes.values(), key=len)
    assert len(largest) * k**10 >= len(seen)
    for order, f in [((0, 1, 2), forward), ((2, 1, 0), reverse)]:
        rules = {}
        for w in largest:
            prefix = ()
            for i in order:
                observations = tuple(f(row[i]) for row in w)
                assert rules.setdefault(prefix, observations) == observations
                prefix += tuple(row[i] for row in w)
    return len(largest)


def matching():
    r = Fraction(27, 25)
    assert (r - Fraction(54, 1000))**3 > r
    assert [(a, b) for a, b in combinations(range(7), 2)
            if not separated(a, b, 7) and a % 2 == b % 2] == [(0, 6)]
    for groups, target in [
        ([(6, 0, 1), (2, 3), (4, 5)], {(1, 6)}),
        ([(5, 6, 0), (1, 2), (3, 4)], {(0, 5)}),
        ([(6, 0, 3), (1, 2), (4, 5)], {(0, 3), (3, 6)}),
    ]:
        assert sorted(sum(groups, ())) == list(range(7))
        assert {(a, b) for group in groups for a, b in combinations(sorted(group), 2)
                if separated(a, b, 7)} == target
        assert all(a % 2 != b % 2 for a, b in target)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    matching()
    for q in (5, 7):
        pools = [(i,) + tuple(range(i+3, q, 2)) for i in (0, 1)]
        print(q, "parity", grid(q, pools, lambda x: x % 2, lambda x: x % 2))
    print(7, "two maps", grid(7, [(0, 3), (1, 4), (2, 5)],
                              lambda x: x % 3, lambda x: x // 3))
    print("PASS: decoder, boundary, grouping, wrap and rational loss checks")
