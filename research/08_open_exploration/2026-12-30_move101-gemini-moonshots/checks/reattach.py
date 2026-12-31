"""Exact small controls for REATTACH.md. No solver required."""
from fractions import Fraction as F
from itertools import combinations, product


def far(x, y, q=7):
    return any((i-j) % q not in (0, 1, q-1) for i, j in zip(x, y))


def check_code(words, q):
    assert len(set(words)) == len(words)
    for x, y in combinations(words, 2):
        assert far(x, y, q)
    for direction in (1, -1):
        rules = {}
        for x in words:
            w = x[::direction]
            for i, a in enumerate(w):
                assert rules.setdefault(w[:i], a % 2) == a % 2


def cells(k, q):
    # Zero stands for the wrap group, other symbols are isolated.
    return list(product(range(0, q-1, 2), repeat=k))


def label(cell, bit, q):
    result = list(cell)
    if bit:
        result[result.index(0)] = q-1
    return tuple(result)


def table_test(q):
    # A single middle symbol. Rows and columns use compatible
    # one-tree rules. Intersections can strictly enlarge the original sets.
    a, d, e, c = ({0}, {2}, {2}, {1, 3})
    universe = a | d | e | c
    rows = [a | d, e | c, universe]
    cols = [a | e, d | c, universe]
    def largest(domain):
        return max((s for r in range(len(domain)+1) for s in combinations(sorted(domain), r)
                    if all(far((x,), (y,), q) for x, y in combinations(s, 2))), key=len)
    h = [[largest(row & col) for col in cols] for row in rows]
    assert len(h[0][0]) > len(a)
    for k, l in product(range(3), repeat=2):
        words = []
        for left, right in product(cells(k, q), cells(l, q)):
            for x in h[min(2, left.count(0))][min(2, right.count(0))]:
                words.append(label(left, x % 2, q) + (x,) + label(right, x % 2, q))
        def counts(t):
            z = (q-3)//2
            single = t*z**(t-1) if t else 0
            return z**t, single, (z+1)**t-z**t-single
        assert len(words) == sum(x*y*len(h[i][j]) for i, x in enumerate(counts(k))
                                 for j, y in enumerate(counts(l)))
        check_code(words, q)


def three_rules():
    # Middle words x+key+y. Distinct x force distinct forward trees, and
    # distinct y force distinct reverse trees. Use all three rule indices.
    tags = [(0, 0), (0, 3), (3, 0)]
    def symbols(cell):
        count = cell.count(0)
        ids = [(0,), (1, 2), (0, 1, 2)][count]
        for b, index in enumerate(ids):
            bits = iter((6*(b % 2), 6*(b//2)))
            yield tuple(next(bits) if x == 0 else x for x in cell), tags[index]
    words = []
    for left, right in product(cells(2, 7), repeat=2):
        for (a, x), (b, y) in product(symbols(left), symbols(right)):
            key = (2*tags.index(x), 2*tags.index(y))
            words.append(a+x+key+y+b)
    assert len(words) == (4+4*2+3)**2
    check_code(words, 7)


def control():
    w = [(x, y) for y, row in [(2, (0, 2, 4)), (4, (1, 3, 5)),
                               (0, (0, 2)), (6, (5,))] for x in row]
    assert len(w) == 9
    assert all(far(x, y) for x, y in combinations(w, 2))
    w0 = [x for x in w if x[0] % 2 == 0]
    assert len(w0) == 5
    # A nontrivial test of the two reverse rules with a common forward rule.
    v = [x[::-1] for x in w]
    u = [x[::-1] for x in w0]
    words = []
    for t, (left, right) in enumerate(product((w0, w), (u, v))):
        for x, y in product(left, right):
            initial = (2, 4) if t < 2 else (6*(x[0] % 2),)
            final = (2, 4) if t % 2 == 0 else (6*(y[-1] % 2),)
            words.extend((i,)+x+y+(j,) for i, j in product(initial, final))
    assert len(words) == 19**2
    check_code(words, 7)
    # Direct parity classes in the middle certify the exact repair size.
    corner = [x+y for x, y in product(w, v)]
    largest = 0
    for a, b in product(range(2), repeat=2):
        sub = [x for x in corner if x[0] % 2 == a and x[-1] % 2 == b]
        check_code(sub, 7)
        largest = max(largest, len(sub))
    assert len(corner)-largest == 4*9+5*4


def constants():
    c, r = F(3317, 1000), F(3258, 1000)
    assert (c*c-2*c)/3 == 1+2*F(2280815, 10**7)
    assert (c*c-5*F(17, 10))/2-1 == F(2512445, 10**7)
    assert (5*(1-2/c)-(F(3318, 1000)**2-10))*c*c/24 > F(447, 1000)
    assert 9*r-18 > F(1066, 1000)*r*r
    assert 9*r-23 > F(595, 1000)*r*r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    control()
    three_rules()
    for q in (5, 7):
        table_test(q)
    print("PASS: 361-word control, 56 deletions, 19 table constructions and constants")
