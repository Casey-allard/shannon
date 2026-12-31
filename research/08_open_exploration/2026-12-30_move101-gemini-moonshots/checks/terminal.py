"""Integer and finite graph controls for TERMINAL.md."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache


def far(x, y, q):
    return (x-y) % q not in (0, 1, q-1)


def conflict(x, y):
    for a, b in zip(reversed(x), reversed(y)):
        if a != b:
            return (a-b) % 2 == 1
    return False


def check_components():
    # Two reverse rules disagree at different positions in different subtrees.
    words = set()
    for bit, c, b, a in product(range(2), range(3), range(2), range(2)):
        words.add((2*a + bit*(c == 1), 2*b + bit*(c == 0), 2*c))
    neighbors = {x: {y for y in words if conflict(x, y)} for x in words}
    remaining = set(words)
    weights = {x: 1 + sum(x) % 3 for x in words}
    loss = 0
    while remaining:
        x = min(remaining)
        right = neighbors[x]
        left = neighbors[min(right)] if right else {x}
        assert left.isdisjoint(right)
        assert all(neighbors[y] == right for y in left)
        assert all(neighbors[y] == left for y in right)
        assert (left | right) <= remaining
        remaining -= left | right
        loss += min(sum(weights[y] for y in side) for side in (left, right))
    def optimum(pool):
        if not pool:
            return 0
        x = min(pool)
        rest = pool - {x}
        return max(optimum(rest), weights[x]+optimum(rest-neighbors[x]))
    assert optimum(words) == sum(weights.values()) - loss


def middle(q):
    # A single letter always fits in two parity trees, the two parity classes.
    choices = [frozenset(s) for k in range(q//2+1)
               for s in combinations(range(q), k)
               if all(far(x, y, q) for x, y in combinations(s, 2))]
    pure = lambda s: len({x % 2 for x in s}) <= 1
    iso = tuple(range(2, q-1, 2))
    k = len(iso)
    wrap = lambda x: (0 if x % 2 == 0 else q-1,)
    @lru_cache(None)
    def compatible(x, y):
        return (any(far(i, j, q) for i, j in zip(x, y))
                and not conflict(x, y) and not conflict(x[::-1], y[::-1]))
    best = count = 0
    for a in choices:
        allowed = [d for d in choices if pure(a | d)]
        for d, e, c in product(allowed, allowed, choices):
            value = k*k*len(a) + k*(len(d)+len(e)) + len(c)
            best = max(best, value)
            count += 1
            # Each occupied endpoint row or column must predict middle parity.
            assert pure(a | d) and pure(a | e)
            assert all(wrap(x)[0] in (0, q-1) for x in c | d | e)
            code = [(i, x, j) for t, s in enumerate((a, d, e, c)) for x in s
                    for i in (iso if t < 2 else wrap(x))
                    for j in (iso if t % 2 == 0 else wrap(x))]
            assert len(code) == value
            for x, y in combinations(code, 2):
                assert compatible(x, y)
    assert best == (q//2)**3
    print(q, "feasible quadruples", count, "maximum", best)


def constants():
    assert (F(13, 27)/F(3318, 1000))**3 > F(54, 1000)**2
    assert F(3318, 1000)**3 * F(16, 100)**2 < 1
    assert F(13, 27)**3 > F(33, 100)**2
    assert F(6, 5)**3 > F(166, 100)
    assert F(16, 100)*F(46, 100) > F(54, 1000)
    c = F(3317, 1000)
    assert c*c - 3*c == 1 + 2*F(257445, 10**7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    check_components()
    for q in (5, 7):
        middle(q)
