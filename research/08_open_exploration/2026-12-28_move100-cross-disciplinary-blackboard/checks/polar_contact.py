"""Single-note Fourier inversion and exact projection controls."""
from itertools import product, combinations
from collections import Counter
from math import cos, pi
from cmath import exp

u = 1/(2*cos(pi/7))
w = exp(2j*pi/7)
for a,b in product(range(7),repeat=2):
    v = (1+2*u)/7 + sum(2*(1+2*u*cos(2*pi*j/7))*(w**(j*(a-b))).real/7 for j in (1,2))
    assert abs(v - (1 if a==b else u if (a-b)%7 in (1,6) else 0)) < 1e-12
points = list(product(range(7),repeat=2))
axes = [(1,j) for j in range(7)]+[(0,1)]
def dot(p,d):
    return sum(a*b for a,b in zip(p,d))%7
for r in (3,4,5,8):
    for ds in combinations(axes,r):
        if r<8:
            missing = next(d for d in axes if d not in ds)
            line = [p for p in points if not dot(p,missing)]
            assert len(line)==7
            assert all(len({dot(p,d) for p in line})==7 for d in ds)
        else:
            for p,q in product(points,repeat=2):
                assert sum(dot(p,d)==dot(q,d) for d in ds)==1+7*(p==q)
good = [(x,y,(2*x+2*y)%7,(2*x-2*y)%7) for x,y in points]
bad = [(x,y,(x+y)%7,(x+2*y)%7) for x,y in points]
for i,j in combinations(range(4),2):
    for words in (good,bad):
        assert Counter((p[i],p[j]) for p in words)==Counter(points)
def count(words):
    return sum(all((a-b)%7 in (0,1,6) for a,b in zip(p,q)) for p,q in product(words,repeat=2))
assert count(good)==49 and count(bad)>49
print("Ordered confusable pairs including diagonal",count(good),count(bad))
