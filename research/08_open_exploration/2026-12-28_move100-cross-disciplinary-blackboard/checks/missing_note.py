"""Exact posterior coefficients and independent entropy derivative controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import log, sin, pi


def entropy(counts):
    s = sum(counts)
    return sum((k/s)*log(s/k) for k in counts if k)


def check(q, code):
    n, M = len(code[0]), len(code)
    L = log(q/2)
    H = {}
    scores = defaultdict(F)
    derivatives = Counter()
    for size in range(n+1):
        for S in combinations(range(n), size):
            lists = defaultdict(list)
            for x in code:
                for bits in product(range(2), repeat=size):
                    lists[tuple((x[i]+b)%q for i,b in zip(S,bits))].append(x)
            H[S] = entropy(list(map(len, lists.values())))-size*log(2)
            if size == n:
                assert all(len(xs)==1 for xs in lists.values())
            for i in set(range(n))-set(S):
                for xs in lists.values():
                    p = Counter(x[i] for x in xs)
                    weight = F(len(xs), M*(2**size)*n)
                    scores[size] += weight*sum((F(p[j],len(xs))-F(1,q))**2
                                               for j in range(q))
                    derivatives[size] += float(weight)*(
                        entropy([p[j]+p[j-1 if j else q-1] for j in range(q)])-log(2))
    for t in (F(1,7),F(1,2),F(19,20)):
        def mon(k):
            return t**k*(1-t)**(n-1-k)
        slope = sum(v*float(mon(len(S))*(len(S)-n*t)/t)/n for S,v in H.items())
        gain = sum(v*float(mon(k)) for k,v in derivatives.items())
        score = sum(v*mon(k) for k,v in scores.items())
        assert abs(slope-gain)<1e-11
        assert .5*sin(pi/(2*q))**2*score-1e-11 <= L-gain <= q*score+1e-11
        assert log(M)/n >= t*(L-q*score)-1e-11
    print(q, M, 'mask sums of exact prediction scores', *map(str,scores.values()))


if __name__=='__main__':
    c = [(7*i//10,7*((3*i)%10)//10) for i in range(10)]
    check(7,c)
    check(7,[x+y for x,y in product(c,repeat=2)])
    check(5,[(i,2*i%5) for i in range(5)])
    for k in range(1,9):
        for good in range(k+1):
            mass = Counter()
            for seed in range(k):
                choices = range(good) if seed < good else [seed]
                for j in choices:
                    mass[j] += F(1,k*len(choices))
            assert all(mass[j] == F(1,k) for j in range(k))
    print('Frozen schedules and numerical entropy identities passed')
    cover = Counter()
    for a in range(7):
        for sign in (-1,1):
            for i,j in product(range(2),repeat=2):
                cover[(a+i)%7,(a+sign+j)%7] += F(1,2)
            for i in range(2):
                cover[(a+i)%7,(a+i+2*sign)%7] += F(1,4)
    assert cover == Counter({(x,(x+d)%7):1 for x in range(7) for d in range(-2,3)})
    assert 2*log(3.318) < log(7)-(3*log(3)+4*log(2))/7+log(5)
    print('Strip weights and label slack verified')
