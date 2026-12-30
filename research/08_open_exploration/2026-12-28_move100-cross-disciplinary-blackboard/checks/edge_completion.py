"""Exact local Gram and cyclotomic checks. Run without -O."""
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


# Coordinates h,b,s_u,s_v have <h,s>=sqrt(p), <b,s>=+/-sqrt(p).
# Record inner products as pairs of coefficients of 1 and sqrt(p).
def gram(x, y):
    return (dot(x, y),
            (x[0]+x[1])*y[2]+(x[0]-x[1])*y[3]
            +(y[0]+y[1])*x[2]+(y[0]-y[1])*x[3])


h = (1, 0, 0, 0)
for n in (5, 7):
    options = [(frozenset([a]), a) for a in range(n)]
    for a in range(n):
        edge = frozenset([a, (a+1) % n])
        options.extend((edge, b) for b in edge)
    checked = 0
    for (F, a), (G, b) in product(options, repeat=2):
        if a == b or len(F | G) != 2 or (a-b) % n not in (1, n-1):
            continue
        # Local order a,b. Endpoint vectors are scaled by sqrt(2).
        x = (1, 1, 0, 0) if len(F) == 2 else (0, 0, 1, 0)
        y = (1, -1, 0, 0) if len(G) == 2 else (0, 0, 0, 1)
        assert gram(x, y) == (0, 0)
        for vec, size in [(x, len(F)), (y, len(G))]:
            assert gram(vec, vec) == (size, 0)
            assert gram(h, vec) == ((1, 0) if size == 2 else (0, 1))
        checked += 1
    assert checked == 8*n
    print(n, checked, "ordered local cases passed")

for m in range(1, 7):
    def read(a):
        t = [a[(j*pow(m, -1, 7)) % 7] for j in range(7)]
        return tuple(x-t[-1] for x in t[:-1])
    readings = Counter(read(a) for a in product(range(2), repeat=7))
    assert len(readings) == 127 and readings[(0,)*6] == 2
    assert len({(sum(a), read(a)) for a in product(range(2), repeat=7)}) == 128
print("All binary subset readings passed")
