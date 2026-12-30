"""Exact phase indices, quotient tile and finite controls."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

pairs = set(product(range(7), repeat=2))
phases = set()
for x, y in pairs:
    d, b = (6*x+y) % 7, (6*x-y) % 7
    assert ((-4*(b+d)) % 7, (4*(d-b)) % 7) == (x, y)
    phases.add((d, b))
assert phases == pairs
noise = Counter(((j-i) % 7, (k-i) % 7)
                for i, j, k in product(range(2), repeat=3))
assert len(noise) == 7 and noise[0, 0] == 2
tile = Counter(((x+i) % 7, (y+j) % 7)
               for x, y in pairs if (x+2*y) % 7 == 0 for i, j in noise)
assert tile == Counter(pairs)
for q in (5, 7):
    hits = Counter()
    for u, v, h in product(range(q), repeat=3):
        for i, j, k in product(range(2), repeat=3):
            hits[(h+i) % q, (h+u+j) % q, (h+v+k) % q] += 1
    assert len(hits) == q**3 and set(hits.values()) == {8}
assert F('5.76')**3 < 7*F('3.02')**3
assert F('1.1')**2 < F('1.22') < (F('3.25')/F('3.02'))**3
print('49 phase pairs, seven translates, C5/C7 incidence and rate checks passed')
