"""Exact face counts and harmonic residues. Run with python3 -B."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check(S, q=7):
    n = len(next(iter(S)))
    axes = range(n)
    F = [0] * (n + 1)
    cost = [0] * n
    score = 0

    def step(z, i, t):
        return z[:i] + ((z[i] + t) % q,) + z[i+1:]

    signs = {}
    for z in S:
        signs[z] = []
        for j in axes:
            hits = [t for t in (-1, 1) if step(z, j, t) in S]
            assert len(hits) <= 1
            signs[z].append(sum(hits))
    K = 0
    for z, f in signs.items():
        u = f.count(0)
        s = [sum(signs[step(z, i, f[i])][j] != f[j]
                 for i in axes if i != j and f[i]) for j in axes]
        K = max(K, u + sum(2**a - 1 for a in s))
        score += 1 - u - sum(Q(2**(a+1)-1, a+1)-1 for a in s)
        for m in axes:
            cost[m] += u + sum(Q(comb(a, r)*comb(m, r), comb(n-1, r))
                               for a in s for r in range(1, min(a, m)+1))
    # Enumerate all potential faces directly from low corners, ignoring signs.
    faces = {z: set() for z in S}
    for m in range(n+1):
        for I in combinations(axes, m):
            for z in S:
                box = set(product(*[(x, (x+1) % q) if i in I else (x,)
                                    for i, x in enumerate(z)]))
                if box <= S:
                    for x in box:
                        assert I not in faces[x]
                        faces[x].add(I)
                    F[m] += Q(len(box), comb(n, m))
    for family in faces.values():
        for I in family:
            if len(I) < n-K:
                assert any(set(I) < set(J) for J in family)
    assert F[0] == len(S) and score <= F[n]
    assert all(n*(F[m]-F[m+1]) <= cost[m] for m in axes)
    return score, F[n]


for q in (5, 7):
    cube = list(product(range(2), repeat=3))
    for mask in range(1, 256):
        check({x for i, x in enumerate(cube) if mask >> i & 1}, q)
    for m in (1, 2):
        shear = {x + tuple((a+b) % q for a, b in zip(x, bits))
                 for x in product(range(q), repeat=m)
                 for bits in product(range(2), repeat=m)}
        assert check(shear, q) == ((1-m)*len(shear), 0)
    assert check({(a+i, a+j) for a in (0, 2) for i, j in product(range(2), repeat=2)}, q) == (8, 8)

for degree in range(8):
    residues = {m % 7 for m in range(-degree, degree+1, 2)}
    assert len(residues) == min(degree+1, 7)
print("Passed 510 nonempty cube subsets, four shears, two packings and degrees 0..7")

from collections import Counter
for n in (3, 4, 5, 8):
    lists = [[x for x in product((0, 2), repeat=n) if sum(x)//2 % 2 == p]
             + [(6,)*n] for p in (0, 1)]
    for i in range(n):
        a, b = [Counter(x[:i]+x[i+1:] for x in words) for words in lists]
        assert a == b
    assert [sum(all((u-v) % 7 in (0, 1, 6) for u, v in zip(x, y))
                for x, y in combinations(words, 2)) for words in lists] == [1, 0]
print("Passed proper marginal and collision controls in 3, 4, 5 and 8 uses")
