"""Pooled wiring arithmetic and a multinomial control with unequal marginals."""
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, factorial, prod
from anneal import board_law

if not __debug__:
    raise RuntimeError("Assertions required")

a, _, _ = board_law()
rstar = 1/a - 4
assert F(".97258") < rstar.lo <= rstar.hi < F(".97259")


def check(l):
    p = l*l
    t = 3*ceil(rstar.lo*p/3)+3
    assert t == 3*ceil(rstar.hi*p/3)+3 < p
    m = 4*p+t
    k = 5*m//3+p
    assert m%3 == 0 and k == 2*m//3+2*p+p+p+t+(p-t)+t
    gap = a*m - p
    assert gap.lo >= 3*a.hi and gap.hi < 6*a.lo
    b, rem = divmod(t,l)
    assert (l-rem)*b+rem*(b+1) == t
    for size, count in ((l-rem,b),(rem,b+1)):
        if not size:
            continue
        w = [((i+1)*count)//l-i*count//l for i in range(l)]
        assert sum(w) == count and set(w) <= {0,1}
        alpha = F(l,4*l+count)
        x = [alpha*(2-F(i*count % l,l)) for i in range(l+1)]
        assert x[-1] == x[0]
        for i,bit in enumerate(w):
            assert x[i]+3*alpha-x[i+1]+(1+bit)*alpha == 1
            assert alpha <= x[i] <= 2*alpha
            assert abs(1-(4+bit)*a.lo+x[i+1]-x[i]) < F(2,l)
    print(m, k, float(gap.lo), "boards, outputs, additive deficit")


for length in (72,135,303):
    check(length)


def multi(seq):
    return factorial(len(seq))//prod(factorial(seq.count(x)) for x in set(seq))


types = [((0,0),(0,1)), ((1,0),(1,1))]
arrangements = set(permutations((0,0,1,1)))
hits = 0
for x,y in product(arrangements,repeat=2):
    pairs = tuple(zip(x,y))
    hits += all(sorted(pairs[2*j:2*j+2]) == list(types[j]) for j in range(2))
assert F(hits,len(arrangements)**2) == F(prod(map(multi,types)),multi((0,0,1,1))**2)
assert F(1,34)-F(1,68) == F(1,68)
print("Pooled multinomial ratio checked")
