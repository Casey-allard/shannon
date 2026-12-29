"""Reproduce the 7 to 23 ratio and exhaust induced heptagons through zero."""

from itertools import product

V = list(product(range(7), repeat=2))


def near(a, b):
    return all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b))


N = {a: {b for b in V if near(a, b)} for a in V}


def cycles(p):
    if len(p) == 7:
        if p[0] in N[p[-1]]:
            yield p
        return
    for x in N[p[-1]] - set(p):
        if not any(y in N[x] for y in p[int(len(p) == 6) : -1]):
            yield from cycles(p + [x])


def possible(v, k):
    if not k:
        return True
    if len(v) < k:
        return False
    while len(v) >= k:
        x = v.pop()
        if possible(v - N[x], k - 1):
            return True
    return False


cs = {tuple(sorted(c)) for c in cycles([V[0]])}
assert len(cs) == 816
for c in cs:
    v = set(V) - set.union(*(N[x] for x in c))
    assert not possible(v, 7)
ten = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
seven = [(r, i) for r in (0, 2) for i in (0, 2, 4)] + [(4, 0)]
out = [(r, i, j) for r in (0, 2) for i, j in ten] + [(4, 0, j) for j in (0, 2, 4)]
for C, k in [(ten, 10), (seven, 7), (out, 23)]:
    assert len(set(C)) == k and all(not near(a, b) for a in C for b in C if a != b)
print("PASS 7, 10, 23 words and 816 rooted induced cycle sets")
