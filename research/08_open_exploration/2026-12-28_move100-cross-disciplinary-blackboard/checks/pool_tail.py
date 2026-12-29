"""Interval and integer checks for the fixed-pool projection estimates."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import isqrt

from anneal import board_law, interval, elementary

if not __debug__:
    raise RuntimeError("Assertions required")

_, P, _ = board_law()
u = (7*P[0]-1)/2
Q = range(7)
L = [interval(1),u,interval(0),interval(0),interval(0),interval(0),u]
K = [[interval(0) for _ in Q] for _ in Q]
for i,j,k in product((-1,0,1), repeat=3):
    K[j+k][i+j-k] += L[i]*L[j]*L[k]
assert all(K[x][(-x)%7].hi == L[x].hi for x in Q)
a,b,r = F(".778"),F(".528"),F("1.03")
assert 2*u.hi < r**4
for n in (2,3):
    for v in product((2,3),repeat=n):
        avg = sum(L[sum(x*y for x,y in zip(v,s))%7] for s in product((-1,1),repeat=n))/2**n
        assert avg.hi < (a if n == 2 else b)

# Bound the normalized positive form over [0,1]^3 by subdivision.
scale = 10**9
den = 2**16


@cache
def upper(i):
    return 1+isqrt(isqrt(scale**4*i**3//den**3))


def certify(box):
    if max(j for i,j in box)*25 <= den:
        # Loss >= 1/4 per unit total activity. Pair and triple gains smaller.
        assert a*r**2/5+b*r**3/75 < F(1,4)
        return 1
    (x,y,z), (X,Y,Z) = ([upper(den-i) for i,j in box], [upper(j) for i,j in box])
    if x*y*z+a*r**2*(X*Y*z+X*y*Z+x*Y*Z)+b*r**3*X*Y*Z <= scale**3:
        return 1
    n = max(range(3),key=lambda h: box[h][1]-box[h][0])
    i,j = box[n]
    mid = (i+j)//2
    assert i < mid < j, box
    return sum(certify(box[:n]+[pair]+box[n+1:]) for pair in ((i,mid),(mid,j)))


print("Hard-port row bound, covering boxes",certify([(0,den)]*3))

# A nonzero signed triple summing to zero either has a 3 (flip it),
# or three copies can regroup by magnitude into constant rows.
for v in combinations_with_replacement(range(4),3):
    if not any(v):
        continue
    for s in product((-1,1),repeat=3):
        if sum(x*y for x,y in zip(v,s))%7 == 0:
            if 3 in v:
                assert 2*3%7 == 6
            else:
                for x in set(v)-{0}:
                    assert any(x*sum(t)%7 in (1,6) for t in product((-1,1),repeat=3))

# On x+y=b, the partial transform in x at frequency j is a positive
# multiple of the inverse transform across the slice (j+i,i) of U.
w = [interval(1), P[1]/(2*P[0]), P[2]/(2*P[0]), interval(0)]
W = [w[min(i,7-i)] for i in Q]
cosine = [(7*v*P[0]-1)/(2*u) for v in W]
# W(3)=0 gives cos(6pi/7)=-1/(2u) as required.
for j in Q:
    weights = [W[i]*W[(j+2*i)%7]*W[j] for i in Q]
    if min(j,7-j)==3:
        assert all(x.hi == 0 for x in weights)
        continue
    for h in range(1,7):
        sq = sum(weights[i]*weights[l]*cosine[((i-l)*h)%7] for i,l in product(Q,repeat=2))
        assert sq.hi < F(".87")**2*sum(weights).lo**2
print("Partial transform ratios < .87 and triple replacements verified")

log = lambda x: elementary("ln",interval(x))
p = F(".06")
assert (p*log(6/p)+(1-p)*log(1/(1-p))).hi < log(1/P[0]).lo/3-F(".02")
assert p*log(F(".87")).hi < F("-.008")


# Three-board U,V,V phase slices. Round up to integer millionths.
from math import ceil
star = [(-1,2),(-2,1),(-2,1)]
ports = [(2,2),(2,5),(3,1),(3,6),(1,3)]
assert [[(a*x+b*y+3)%7-3 for a,b in ports] for x,y in star[:2]] == [
    [2,1,-1,2,-2],[-2,1,2,0,1]]
assert [K[x][y] for x,y in star[:2]] == [u*u,u*u*u]
assert all(K[(-i)%7][2*i%7].hi == 0 for i in (2,3,4,5))
scale = 10**6
table = [[ceil(scale*w.hi) for w in row] for row in K]
def lines(a,b):
    return [[(table[(x+i*a)%7][(y+i*b)%7],int(bool((x+i*a)%7 or (y+i*b)%7)))
             for i in Q] for x,y in product(Q,repeat=2)]


peak = [0]*4
for first,second,third in product(*(lines(*d) for d in star)):
    mass = sum(a*b*c for (a,_),(b,_),(c,_) in zip(first,second,third))
    weight = min(i+j+k for (_,i),(_,j),(_,k) in zip(first,second,third))
    peak[weight] = max(peak[weight], mass)
assert all(F(v,scale**3)<F("1.018")*F(".76")**i for i,v in enumerate(peak))
p = F(".045")
cost = F(".101")*log(F("1.018")).hi
small = 2*cost+(p*log(48/p)+(1-p)*log(1/(1-p))).hi-log(1/P[0]).lo/3
large = cost+p*log(F(".76")).hi
assert max(small,large)+F(".005") < F("-.0054")
print("Three-board line maxima in 10^-18 units",peak)

# B142. Auxiliary single-coordinate majorant and ball exponents.
T = 1/P[0]
coef = [interval(F(5,7))]+[-2*cosine[3*j%7]/7 for j in range(1,7)]
mag = [v if v.lo>0 else -v for v in coef]
assert all(v.lo>0 for v in mag) and max(v.hi for v in mag[1:]) < F(".258")
assert coef[1].lo > 0 and coef[6].lo > 0
for x in Q:
    q = sum(mag[j]*cosine[x*j%7] for j in Q)
    assert 0 < q.lo <= q.hi < F("1.72")
assert all(K[0][j].lo >= u.lo**3 for j in range(1,7))
assert max(F(".258"),T.hi/7)<3*u.lo**3<3*u.hi**3<1
p = F(".01")
ball = (p*log(6/p)+(1-p)*log(1/(1-p))).hi
assert ball+log(F(5,7)).hi < 0
assert ball+max(log(T/7).hi,log(1/T).hi) < -3*F(".005")
print("Positive plateau majorant and projection exponents verified")
