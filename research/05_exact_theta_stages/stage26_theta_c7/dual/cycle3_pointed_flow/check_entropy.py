"""Replay positive-cell heat profiles from disjoint physical footprints."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]


def occupied(code):
    dim = len(code[0])
    cells = {tuple((a+b)%7 for a,b in zip(x,offset,strict=True))
             for x in code for offset in product(range(2),repeat=dim)}
    assert len(cells) == len(set(code)) * 2**dim
    return cells


def private_load(code, q):
    weights = Fraction(0)
    for x,y in product(code,repeat=2):
        delta = [(a-b)%q for a,b in zip(x,y,strict=True)]
        separated = sum(d not in (0,1,q-1) for d in delta)
        if x != y:
            assert separated
        if separated == 1:
            h = sum(d in (1,q-1) for d in delta)
            weights += Fraction(1,2**h)
    return weights / len(code)


def check_feedback():
    # A random linear shear makes every difference of distinct prefixes uniform
    # in the one-dimensional quotient by the graph of the slope-two map.
    for q in (5,7):
        base = [(i,2*i%q) for i in range(q)]
        load = private_load(base,q)
        feedback = []
        for slope in range(q):
            code = [(i,j,u,(v+slope*i)%q) for i,j in base for u,v in base]
            feedback.append(private_load(code,q))
        mean = sum(feedback) / q
        assert mean == load * (1+Fraction(4,q))
        print(f'C{q} two-block private load, exact mean across shears',mean)


def main():
    check_feedback()
    square = [(7*k//10%7,21*k//10%7) for k in range(10)]
    cells = occupied(square)
    counts = Counter(((x+i)%7,(y+j)%7) for x,y in cells
                     for i,j in product((-1,0,0,1),repeat=2))
    collision = Fraction(49 * sum(n*n for n in counts.values()), sum(counts.values())**2)
    assert collision == Fraction(210357,204800)
    print('one-step square collision factor',collision)

    seed = ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt'
    code = [tuple(map(int,line.split())) for line in seed.read_text().splitlines() if line.strip()]
    assert len(code) == 367
    cells = occupied(code)
    profiles = []
    for axis in range(5):
        fibers = Counter(x[:axis]+x[axis+1:] for x in cells)
        hist = Counter(fibers.values())
        assert set(hist) <= {2,4,6}
        profiles.append([hist[k] for k in (2,4,6)])
    assert profiles == [[271,747,1369],[267,758,1363],[259,774,1355],
                        [236,811,1338],[237,806,1341]]
    deficit = log(7**5/len(cells))
    gain_sum = sum(n*k*log(7/k) for profile in profiles
                   for k,n in zip((2,4,6),profile,strict=True)) / len(cells)
    # This integer comparison proves deficit/gain_sum < 1/4 without floating point.
    counts = [sum(k*profile[i] for profile in profiles) for i,k in enumerate((2,4,6))]
    lhs = (7**5)**(4*len(cells)) * 2**counts[0] * 4**counts[1] * 6**counts[2]
    rhs = len(cells)**(4*len(cells)) * 7**sum(counts)
    assert lhs < rhs
    print('367-word fibers by axis [2,4,6]',profiles)
    print('full refresh deficit and sum of single-coordinate gains',deficit,gain_sum)
    print('joint/single ratio',deficit/gain_sum,'< 1/4 (integer verification)')


if __name__ == '__main__':
    main()
