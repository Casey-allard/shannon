"""Exact Gram comparisons for every two-bit truth table in PAIR_GATES."""
from fractions import Fraction as F
from itertools import product
from math import lcm

if not __debug__:
    raise RuntimeError("Run without -O")

lo, hi = F(".554958132"), F(".554958133")
cubic = lambda x: x**3-2*x**2-x+1
assert cubic(lo) > 0 > cubic(hi)
s = 7/(1+2*lo)-1
assert 7/(1+2*hi)-1 > 2 and 14/(1+2*lo)**2 < 4
# Each Gram entry below has derivative magnitude < 10.
margin = F(".000001")
assert 42*10*(hi-lo) < margin


def close(a, b):
    return (a-b) % 7 in (0, 1, 6)


def w(a):
    return F(1) if a == 0 else lo if close(a, 0) else F(0)


def R(a, b):
    return w(a)*w(b)+(1-w(a))*(1-w(b))/s


def key(x, y, swap):
    words = []
    for a, b in ((x, y), (y, x)):
        for l, r in product((1, -1), repeat=2):
            t = tuple(c*d % 7 for c, d in zip((l, r, l, r), a+b))
            words.append(t)
            if swap:
                words.append((t[1], t[0], t[3], t[2]))
    return min(words)


def gram(rows, swap, nums):
    keys = sorted({key(x, y, swap) for x in rows for y in rows
                   if x != y and all(close(i, j) for i, j in zip(x, y))})
    assert len(keys) == len(nums)
    return {k: F(v, 10000) for k, v in zip(keys, nums)}


def certify(matrix):
    # Sylvester using fraction-free elimination after a common rescaling.
    assert matrix == list(map(list, zip(*matrix)))
    scale = lcm(*(x.denominator for row in matrix for x in row))
    A = [[int(scale*x) for x in row] for row in matrix]
    last = 1
    for k in range(len(A)):
        assert A[k][k] > 0, k
        for i in range(k+1, len(A)):
            for j in range(k+1, len(A)):
                q, rem = divmod(A[i][j]*A[k][k]-A[i][k]*A[k][j], last)
                assert rem == 0
                A[i][j] = q
        last = A[k][k]


def missing():
    rows = [(a, b) for a, b in product(range(7), repeat=2) if w(a)*w(b) == 0]
    G = gram(rows, True, [9894, 5055, 4083, 0, 5055, 4083, 0, 7550, 2289,
                          5253, 4032, 2357, 3690, 5824, 1912, 6010, 3190,
                          4348, 3208, 5385, 2834, 5200, 2480])

    def residual(x, y):
        a, b = x
        c, d = y
        entry = F(".99")-margin if x == y else G.get(key(x, y, True), F(0))
        return entry-R(a, c)*R(b, d)

    assert len(rows) == 40
    certify([[residual(x, y) for y in rows] for x in rows])


def directed():
    rows = list(product(range(1, 7), range(7)))
    core = list(product(range(1, 7), range(2, 6)))
    G = gram(core, False, [6356, 4868, 4868, 3418, 4868, 4868, 0, 9098,
                           3926, 3926, 0, 3926, 3926, 0, 9098, 5856, 5856,
                           0, 5856, 0])

    def good(x):
        return x in core or (2 <= x[0] <= 5 and x[1] == 0)

    def entry(x, y):
        if x == y:
            return F(".92") if good(x) else F(1)
        if x in core and y in core:
            return G.get(key(x, y, False), F(0))
        if good(x) and good(y) and x[1] == y[1] == 0 and x[0]//2 == y[0]//2:
            return F(".90")
        return F(0)

    def residual(x, y):
        a, b = x
        c, d = y
        P = F(1) if b == d else lo if close(b, d) else F(0)
        projection = w(a)*w(c)*P+(1-w(a))*(1-w(c))*R(b, d)/s
        return entry(x, y)-int(x == y)*margin-projection*F(".00001")**(
            int(not good(x))+int(not good(y)))

    assert len(rows) == 42
    certify([[residual(x, y) for y in rows] for x in rows])


if __name__ == "__main__":
    missing()
    directed()
    print("PASS pair gates: missing 11 (40 rows), directed 01 (42 rows), exact pivots")
