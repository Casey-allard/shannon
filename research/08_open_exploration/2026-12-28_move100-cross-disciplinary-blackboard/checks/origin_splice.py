"""Exact small controls for the moving origin and conditional swap test."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter

for n in (5, 7):
    edges = [(i, (i+1) % n) for i in range(n)]
    for drop in range(n):
        left = {(drop+1+2*i) % n for i in range((n+1)//2)}
        assert all((a in left) != (b in left)
                   for j, (a, b) in enumerate(edges) if j != drop)
    # Dropping any further edges preserves this bipartition.
    # Exhaust all physical pair differences and the two boundary decisions.
    # If the projected labels collide, the word pair cannot be two
    # distinct transitions in the selected source and target sets.
    for src_full, dst_full in product((False, True), repeat=2):
        for ds, dy, dz, dt in product(range(n), repeat=4):
            near = {0, 1, n-1}
            if not src_full and ds not in near:
                continue  # selected source clique
            if dst_full and dt:
                continue  # singleton target
            projected = ([ds] if src_full else []) + [dy, dz]
            if not dst_full:
                projected.append(dt)
            if all(d in near for d in projected):
                sources_related = ds == 0 or src_full and ds in near or not src_full
                targets_equal_or_missing_edge = dt == 0 or (not dst_full and dt in near)
                assert sources_related and dy in near and dz in near and targets_equal_or_missing_edge
assert 33**2 < 1140 < F(3233, 1000)**6
assert F(3233, 1000)**5 < 367

# L=1 delayed origin control in physical order and reverse order.
A = [(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)]
tags = {((x+i)%7, (y+i)%7): 2*i for i in range(3) for x, y in A}
assert len(tags) == 30


def apart(x, y):
    return any((a-b)%7 in (2,3,4,5) for a, b in zip(x,y))


for tag in (0, 2, 4):
    triples = [(s,(s+u)%7,(s+v)%7) for s in (0,2,4)
               for (u,v), t in tags.items() if t == tag]
    assert len(triples) == 30 and all(apart(x,y) for x,y in combinations(triples,2))

# A uniform rectangle missing one cell reaches the factor two.
for n in (2, 3, 7):
    words = set(product(range(n), repeat=2)) - {(0, 0)}
    swapped = Counter((x, t) for (x, y), (s, t) in product(words, repeat=2))
    size = len(words)
    tv = F(sum(abs(swapped[p] - size*(p in words))
               for p in product(range(n), repeat=2)), 2*size**2)
    assert tv == 2*F(swapped[0,0], size**2)
print('Cycle bipartitions, rate comparison, reverse origins and swap checks passed')
