"""Exact overlap moments and deleted-face certificates."""
from fractions import Fraction as Q
from itertools import product, combinations


def shared(k, t):
    return (2**(t+1)-2)*4**(k-1-t)+(2**(k-t)-1)**2


def permits(q, k, R):
    return all(q**t*shared(k, t) < R**t*(2**k-1)**2 for t in range(1, k))


for k in range(2, 14):
    patterns = set(product((0, 1), repeat=k-1)) | set(product((0, -1), repeat=k-1))
    assert len(patterns) == 2**k-1
    for t in range(1, k):
        counts = {}
        for p in patterns:
            counts[p[:t]] = counts.get(p[:t], 0) + 1
        assert sum(x*x for x in counts.values()) == shared(k, t)

assert permits(7, 10, Q(13, 4)) and permits(7, 13, Q(331, 100))
assert not permits(7, 14, Q(3318, 1000))
assert permits(5, 3, Q(11, 5))
print('Overlap moments through k=13 and strict thresholds passed')

n = 3
bits = [1 << i for i in range(n)]
cube = set(range(1 << n))
for mask in range(1, 255):
    S = {x for x in cube if mask >> x & 1}
    u = max(sum((x ^ j) not in S for j in bits) for x in S)
    a = max(sum((x ^ i) in S and (x ^ i ^ j) in S for i in bits)
            for x in S for j in bits if (x ^ j) not in S)
    assert len(S) >= 2**(n-u)
    for y in cube-S:
        assert sum((y ^ i) in S for i in bits) <= 1+u+a
        assert any(all((x ^ y) & sum(I) for x in S)
                   for d in range(min(n, 2**(u-1)*(1+u+a))+1)
                   for I in combinations(bits, d))
print('All 254 nonconstant three-bit masks passed')

assert 14*Q(2*3318, 7000)**64 < 1
assert Q(2854, 1000)**50 * 50**50 * Q(7, 2) < Q(323, 100)**50 * 49**49
assert Q(602, 100)*Q(33177, 10000)/7 < Q(2854, 1000)
print('Alignment union bound, container mean and codimension 1/50 passed')

# Conditional expectation of overlap for a biased product draw.
for q in (5, 7):
    p = [Q(i+1, q*(q+1)//2) for i in range(q)]
    g = [p[x]+(p[x-1]+p[(x+1) % q])/2 for x in range(q)]
    assert sum(g) == 2
    for x, y in product(range(q), repeat=2):
        def width(i, j):
            return len({i, (i+1) % q} & {j, (j+1) % q})
        assert g[x]*g[y] == sum(p[i]*p[j]*width(x, i)*width(y, j)/4
                                for i, j in product(range(q), repeat=2))
assert Q(602, 100)*Q(7, 2)/7 < Q(31, 10)
print('Conditional overlaps and biased container slack passed')

for q in (5, 7):
    unit = set(product(range(2), repeat=3))
    def covered(v):
        return unit & {tuple((x+y) % q for x, y in zip(z, v)) for z in unit}
    for v, w in combinations(set(product((-1, 0, 1), repeat=3))-{(0, 0, 0)}, 2):
        assert (len(covered(v) | covered(w)) > 7) == (
            sum(map(abs, v)) == 1 and all(x == -y for x, y in zip(v, w)))
print('Opposite halves passed on both cycles')
