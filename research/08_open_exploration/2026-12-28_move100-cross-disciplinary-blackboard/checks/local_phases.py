"""Check projection lifting examples and the released-site construction."""
from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")
Z = range(7)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % 7


def minus(x, y):
    return tuple((a-b) % 7 for a, b in zip(x, y))


def pairs(C):
    return Counter(minus(x, y) for x, y in product(C, repeat=2))


def lines(n):
    for i in range(n):
        for t in product(Z, repeat=n-i-1):
            yield (0,)*i+(1,)+t


def translate(C, t):
    return {minus(x, t) for x in C}


def plane_tests():
    # Test all 57 directions of kernels of rank-two maps in dimension 3.
    # A quotient is represented by normalizing the pivot coordinate to zero.
    X = list(product(Z, repeat=3))
    A = set(X[:147])
    f = {x: 1+7*(x in A) for x in X}
    assert sum(f.values()) == 7*196
    assert sum(q*q for q in f.values()) == 49*196
    true = pairs(set(X)-A)
    for t in X:
        assert sum(f[x]*f[minus(x, t)] for x in X) == 49*true[t]
    S = {(0, 0, 0), (2, 0, 0), (4, 0, 0)}
    v = (1, 1, 1)
    h = Counter(dot(x, v) for x in S)
    fake = {x: 49*(x in S)+h[(dot(x, v)-1) % 7]-h[dot(x, v)] for x in X}
    bad = []
    for u in lines(3):
        k = u.index(1)
        a, b = Counter(), Counter()
        for x in X:
            y = minus(x, tuple(x[k]*j for j in u))
            a[y] += f[x]
            b[y] += fake[x]
        assert len(a) == 49 and all(val >= 0 and val % 7 == 0 for val in a.values())
        if any(val < 0 or val % 49 for val in b.values()):
            bad.append(u)
    assert bad == [u for u in lines(3) if dot(v, u) == 0] and len(bad) == 8
    print("Rank two, 57 quotients. Mass 196 passes all. Mass 3 fails on eight.")


def separated(C):
    return all(any(i in (2, 3, 4, 5) for i in minus(x, y))
               for x, y in combinations(C, 2))


def box(x):
    return {minus(x, y) for y in product((-1, 0, 1), repeat=4)}


def hood(C):
    return set().union(*map(box, C))


def pack(candidates):
    available = set(candidates)
    boxes = {x: box(x) for x in candidates}
    out = set()
    while available:
        x = min(available, key=lambda y: (len(boxes[y] & available), y))
        out.add(x)
        available -= boxes[x]
    return out


def insertion():
    def pair(i, j):
        return (i, 2*i % 7, j, 2*j % 7)

    base = (0, 1, 2, 4)
    H = {pair(i, j) for i, j in product(Z, repeat=2)}
    A = {pair(i, j) for i, j in product(base, repeat=2)}
    S = {pair(i, j) for i, j in product(Z, repeat=2)
         if not i*j or (i == j and i in base)}
    U = translate(S, pair(1, 1))
    assert A | U <= H and separated(H) and pairs(A) == pairs(U)
    assert len(hood(H)) == 2401
    free = hood(A)-hood(U)
    Q = pack(free)
    assert len(free) == 758 and len(Q) == 62 and len(A & U) == 2
    assert Q <= free and separated(U | Q) and len(U | Q) == 78
    assert len(hood(U | Q)) == 2401
    # A plain translation also frees many sites. Keep this comparison explicit.
    control = translate(A, pair(1, 1))
    assert len(pack(hood(A)-hood(control))) == 64
    print("Released sites 758. Insertions 62. Enlarged code 78. Translation control 64.")


if __name__ == '__main__':
    plane_tests()
    insertion()
