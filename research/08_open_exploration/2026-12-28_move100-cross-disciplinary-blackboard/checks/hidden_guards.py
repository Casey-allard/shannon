"""Finite checks for the guard design, wraparound and mask derivative."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

q = 7
rows = [frozenset((x, (a*x*x+b*x+c) % q) for x in range(q))
        for a, b, c in product(range(q), repeat=3)]
assert len(set(rows)) == q**3
assert Counter(p for row in rows for p in row) == {
    p: q**2 for p in product(range(q), repeat=2)}
assert max(len(a & b) for a, b in combinations(rows, 2)) == 2

for width in (1, 2, 3, 5, 8):
    d = 2*width
    for n in (5, 7):
        assert all(((a+j)//d-a//d) % n in (0, 1)
                   for a in range(n*d) for j in range(d+1))
        assert set(Counter(i//d for i in range(n*d)).values()) == {d}
        # Exact residue mixing after many fair bits, including every offset.
        m = (n*d)**2
        bins = [0]*(n*d)
        coefficient = 1
        for i in range(m+1):
            bins[i % (n*d)] += coefficient
            coefficient = coefficient*(m-i)//(i+1)
        assert all(abs(n*d*x-2**m)*10 < 2**m for x in bins)

# Four two-bit blocks, posterior uniform on strings of even parity
# on bits 0,1,2,4. A reveal has one bit of deficit iff all four appear.
blocks = range(4)
parity = {0, 1, 2, 4}


def deficit(hidden):
    return int(parity.isdisjoint(hidden))


def expectation(t, skip=None):
    total = 0
    active = [b for b in blocks if b != skip]
    for choices in product((-1, 0, 1), repeat=len(active)):
        hidden = {2*b+c for b, c in zip(active, choices) if c >= 0}
        prob = (t/2)**len(hidden)*(1-t)**(len(active)-len(hidden))
        if skip is None:
            total += prob*deficit(hidden)
        else:
            total += prob*sum(deficit(hidden)-deficit(hidden | {2*skip+i})
                              for i in range(2))/2
    return total


for t in (F(0), F(1, 6), F(1, 2), F(1)):
    assert expectation(t) == (1-t)*(1-t/2)**2
    assert sum(expectation(t, b) for b in blocks) == (
        (1-t/2)**2 + (1-t)*(1-t/2))
print('Quadratic incidences, wrapped bins, fair sums and parity derivative passed')
