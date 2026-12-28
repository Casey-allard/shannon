"""Rational bounds on all numerical thresholds and the missing-letter test."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(u):
    return 1-u-2*u*u+u**3


# u is the root in (1/2,1), where the cubic is strictly decreasing.
lo,hi = F(5549581,10**7),F(5549582,10**7)
assert cubic(lo)>0>cubic(hi)
T = 7/(1+2*lo)
t = T**3/7
assert T*7/3 < F(2783,1000)**2
assert 2*(2+1/hi)/(4-1/hi)**2 > F(3,2)
# atanh expansion of log(1+2u)
x = lo/(1+lo)
assert 2*(x+x**3/3+x**5/5) > F(74,100)
assert 2/((1+2*lo)*F(74,100)) < F(13,10)
assert t < F(522,100)
assert t**20 * hi**13 * 7 < F(3922,1000)**20
assert t**20 * hi**13 < F(3558,1000)**20
# t/40 * exp(3 H(13/60)) * 2^(13/20) < 1
assert (t/40)**20 * 2**13 * 60**60 < 13**13 * 47**47
print("PASS: sampling, Gaussian comparison, quotient short shells and check counts")

Q = list(product(range(7),repeat=2))
B = [(a,b) for a,b in Q if {a,b,(-2*a-3*b)%7} & {3,4}]
D = {((b-2*a)%7,(c-3*a)%7) for a,b,c in product((-1,0,1),repeat=3)}
assert len(B)==32 and len(D)==27
# z=2cos(2pi/7), the unique positive root.
zl,zh=F(1246979,10**6),F(1246980,10**6)
assert zl**3+zl**2-2*zl-1<0<zh**3+zh**2-2*zh-1
cs=[(2,2),(zl,zh),(zl**2-2,zh**2-2),(1-zh-zh**2,1-zl-zl**2)]
mass={}
for a,b in Q:
    residues=[(a*i+b*j)%7 for i,j in B]
    bounds=[sum(cs[min(r,7-r)][k] for r in residues) for k in (0,1)]
    lower,upper=[(1-v/F(64))/49 for v in reversed(bounds)]
    assert 0 <= lower <= upper < F(1,40)
    assert (lower==0) == ((a,b)==(0,0))
    mass[a,b]=upper


def near(q,r):
    return tuple((b-a)%7 for a,b in zip(q,r)) in D


def maximal(clique,choices,excluded):
    if not choices and not excluded:
        yield clique
    while choices:
        v=choices.pop()
        yield from maximal(clique+[v],[w for w in choices if near(v,w)],
                           [w for w in excluded if near(v,w)])
        excluded.append(v)


sizes=Counter()
for C in maximal([],Q.copy(),[]):
    assert sum(mass[q] for q in C) < F(17,100)
    sizes[len(C)]+=1
assert sizes=={7:1330,8:49}
assert sum(sizes.values())*(t*F(17,100))**64 < 1
# Union bound on pairs of Hamming distance <= n/100.
assert (t*t/40)**100 * 48 * 100**100 < 99**99
print("PASS: p(0)=0, max p<1/40, clique mass<.17, collision and clique bounds",sizes)
