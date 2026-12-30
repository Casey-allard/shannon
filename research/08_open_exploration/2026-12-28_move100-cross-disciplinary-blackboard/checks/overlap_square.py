"""Exact checks for five overlapping codes."""
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(5)
X = [frozenset((i,)) for i in Z]
P = [frozenset((i, (i+1) % 5)) for i in Z]
Y = [frozenset(Z)-p for p in P]


def safe(a, b):
    return any(x != y and x & y for x, y in zip(a, b))


def square(left, right, slope=2, shift=0, signs=None):
    """Return a certified score and the selected patterns."""
    assert slope in (2, 3)
    w, t = (dict(zip(X+P+Y, sum(profile, []))) for profile in (left, right))
    cells, extras = {}, []
    for i in Z:
        j = (slope*i+shift) % 5

        def local(a, b):
            u, v = (i+a) % 5, (j+b) % 5
            singleton = [(P[i] & P[u], Y[j]), (Y[i], P[j] & P[v])]
            bonus = [w[r]*t[s] for r, s in singleton]
            score = ((w[P[u]]-w[Y[u]])*t[Y[j]]
                     + w[Y[i]]*(t[P[v]]-t[Y[v]]) + max(bonus))
            return score, u, v, singleton[bonus.index(max(bonus))]

        if signs:
            _, u, v, extra = local(signs[i], signs[i+5])
        else:
            _, u, v, extra = max((local(a, b) for a, b in product((-1, 1), repeat=2)),
                                 key=lambda x: x[0])
        cells[i, j] = P[i], P[j]
        cells[u, j] = P[u], Y[j]
        cells[i, v] = Y[i], P[v]
        extras.append(extra)
    assert len(cells) == 15
    for i, j in product(Z, repeat=2):
        cells.setdefault((i, j), (Y[i], Y[j]))
    rows = list(cells.values())+extras
    assert all(safe(a, b) for a, b in combinations(rows, 2))
    return sum(w[a]*t[b] for a, b in rows), rows


if __name__ == '__main__':
    assert not safe((P[0], P[0]), (P[3], Y[0]))
    zero = [0]*5
    for choices in product((-1, 1), repeat=10):
        a, b = ([1]*5, [2]*5, [1]*5), (zero, [2]*5, [1]*5)
        assert square(a, b, signs=choices)[0] == square(b, a, signs=choices)[0] == 55
    for y, z in product((zero, [9, 1, 4, 0, 2], [1]*5), repeat=2):
        for d, e in product((0, 1, 7), repeat=2):
            p, q = [a+d for a in y], [a+e for a in z]
            m, n = sum(y)+2*d, sum(z)+2*e
            for slope, shift in product((2, 3), Z):
                assert square((zero, p, y), (zero, q, z), slope, shift)[0] == m*n+d*e
    # Prior single-pendant H6 in membership order B,V,D,A,H.
    h = (zero, [359, 8, 26, 19, 8], [322, 0, 0, 0, 0])
    assert square(h, h)[0] == 134753
    print("1024 mixed choices, both singleton sides, unequal weights and H6 passed")
    for m, n, d in ((367, 5, 21), (8*7**5, 10, 13177),
                    (367**2, 10, 10531), (134753, 10, 9678)):
        assert isqrt(int(Fraction('3.2588588840205')**(2*n)-m*m))+1 == d
        print(n, m, d)


def label_square():
    labels = range(7)
    strips = [{i, (i+1) % 7} for i in labels]

    def allowed(a, b):
        return all((i-j) % 7 not in (0, 1, 6) for i in a for j in b)

    rows = [a for k in range(4) for a in combinations(labels, k)
            if all(allowed((i,), (j,)) for i, j in combinations(a, 2))]

    def extend(t):
        if len(t) == 7:
            if sum(map(len, t)) == 10 and allowed(t[0], t[-1]):
                yield {(i, j) for i, row in enumerate(t) for j in row}
            return
        # Exactly one consecutive row pair sums to two. The rest sum to three.
        for row in rows:
            if t and (len(row)+len(t[-1]) not in (2, 3) or not allowed(t[-1], row)):
                continue
            yield from extend(t+[row])

    achieved = set()
    tens = list(extend([]))
    assert len(tens) == 980
    for words in tens:
        tight = [s for s in labels
                 if all(sum(w[k] in strips[s] for w in words) == 3 for k in (0, 1))]
        hit = {(s, t) for s, t in product(tight, repeat=2)
               if any(i in strips[s] and j in strips[t] for i, j in words)}
        for count in range(1, 6):
            for selected in combinations(tight, count):
                if all(pair in hit for pair in product(selected, repeat=2)):
                    achieved.add(selected)
    expected = {chosen for count in range(1, 5) for chosen in combinations(labels, count)
                if any(not edge.intersection(chosen) for edge in strips)}
    assert achieved == expected
    a = (1, 2, 2, 3, 3, 3, 3)
    W = {(i, j) for i, row in enumerate([(0,), (2, 4), (6,), (1, 3), (5,), (1,), (3, 5)])
         for j in row}
    assert W in tens and sum(a[i]*a[j] for i, j in W) == 65
    assert 64*7**10 < Fraction("3.2588588840205")**20
    assert Fraction("3.259828")**20 < 65*7**10
    print("17 occurrences:", len(tens), "tens,", len(achieved), "successful supports")


if __name__ == '__main__':
    label_square()
