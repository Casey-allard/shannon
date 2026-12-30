"""Finite controls for the compound construction. No numerical capacity claim."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict


def check(n, groups, schedule):
    cells = {a:i for i,g in enumerate(groups) for a in g}
    assert set(cells) == set(range(n))
    def gap(a,b):
        return min((a-b)%n,(b-a)%n)
    seen = defaultdict(F)
    for row, weight in schedule:
        assert [cells[x] for x in row] == list(range(len(groups)))
        for a,b in combinations(row,2):
            assert gap(a,b) >= 2 and {a,b} != {0,2}
        for a,g in zip(row,groups):
            seen[a] += weight * F(len(g),n)
    assert all(seen[a] == F(1,n) for a in range(n))
    for a,b in product(range(n),repeat=2):
        for mode in ('chord','cells'):
            def separates(i):
                x,y = (a-i)%n,(b-i)%n
                if mode == 'cells':
                    return cells[x] != cells[y]
                return gap(x,y) >= 2 and {x,y} != {0,2}
            assert all(separates(i) for i in range(n)) == (gap(a,b) > 2)
    if n == 7:
        for a,b in combinations(range(n),2):
            assert (gap(a,b)==3) == (gap(2*a,2*b)==1)
    print(n, "uniform mixture, separation and rotation tests passed")


if __name__ == '__main__':
    check(7,[(0,1,2),(3,4),(5,6)],
          [((0,3,5),F(1,3)),((1,3,5),F(1,6)),
           ((1,4,6),F(1,6)),((2,4,6),F(1,3))])
    check(5,[(0,1,2),(3,4)],
          [((0,3),F(1,3)),((1,3),F(1,6)),
           ((1,4),F(1,6)),((2,4),F(1,3))])
