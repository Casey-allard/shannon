"""Rational verification of the paid exchange and line inequalities."""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")

lo, hi = Q(14, 25), Q(57, 100)
cut = Q(19, 100)
assert lo*(1-cut) > cut
assert lo*(1-hi)/(1+hi-lo**2) > cut
I = range(7)
for triple in combinations(I, 3):
    assert any((i-j) % 7 not in (2, 5) for i,j in combinations(triple, 2))


def apply(v):
    return [v[i]+s*(v[i-1]+v[(i+1)%7]) for i in I]


def dot(v,w):
    return sum(x*y for x,y in zip(v,w))


for s in (lo, hi):
    # End, next, middle of the reflected six-vertex path.
    b = (1-s-s/(1+s))/(1-s*s-s*s/(1+s))
    a, c = 1-s*b, (1-s*b)/(1+s)
    m = [c,b,a,0,a,b,c]
    u = apply(m)
    assert min(m) == 0 and u[3] > 1 and all(u[i]==1 for i in I if i!=3)
    shifts = [[-100,50,0,0,0,0,50], [0,40,-62,22,0,0,0], [0,0,0,0,22,-62,40]]
    for mask in product((0,1), repeat=3):
        d = [Q(9,4000)*dot(mask,v) for v in zip(*shifts)]
        q = [x+y for x,y in zip(m,d)]
        assert sum(d)==0 and min(q)>=0
        delta = dot(q,apply(q))-dot(m,u)
        assert delta == 2*dot(u,d)+dot(d,apply(d))
        if all(mask):
            assert dot(u,d)>0 and delta<0
            print(s, "scaled cost change", delta)
        elif any(mask):
            assert delta>0
