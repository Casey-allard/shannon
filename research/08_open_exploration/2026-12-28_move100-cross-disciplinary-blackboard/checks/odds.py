"""Exact thresholds for ODDS and ASSIGNED, and a small numerical Gram replay."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
import math

if not __debug__:
    raise RuntimeError("Assertions required")


def log_lo(x):
    # For x<1 omit the negative tail only after subtracting an upper bound.
    z = (x-1)/(x+1)
    n = 16
    return 2*sum(z**j/j for j in range(1, 2*n, 2)) - (
        2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z)) if z < 0 else 0)


def log_hi(x):
    return -log_lo(1/x)


def cubic(x):
    return 8*x**3-4*x**2-4*x+1


lo, hi = Q("0.90096886"), Q("0.90096888")
assert cubic(lo) < 0 < cubic(hi)
gamma = Q(111,200)
assert 1/(2*lo) < gamma
assert log_hi(Q(1,2)+gamma) < Q("0.05355")
g2 = 2*lo-1
assert g2*g2*Q(95,100)*Q(15,100)-Q(5,100)*Q(85,100) > Q("0.049")
assert 2*(2*hi-1)/(2*hi) < Q(9,10)
assert 2*(1-g2)/(7*(1+g2)) < Q("0.032")
assert log_lo(1+1/hi)/(7*Q(3,2)*log_hi(Q(7,3))) > Q("0.083")
print("PASS asymmetric cut and predictor thresholds (rational)")

ts = [Q(t,1000) for t in (0,71,152,247,357,484,631,802,1000)]


def cumulative(x):
    return x/(gamma**2+(1-gamma**2)*x)


def diff(a):
    return [y-x for x,y in zip(a,a[1:])]


p, q = diff(list(map(cumulative,ts))), diff(ts)
assert sum(p) == sum(q) == 1
b = [x/(x+y) for x,y in zip(p,q,strict=True)]
assert all(b[i] <= b[j] for i in range(8) for j in range(i+1))
js = sum(x*log_lo(2*z)+y*log_lo(2*(1-z))
         for x,y,z in zip(p,q,b,strict=True))/2
assert js > Q("0.05379")
print("PASS eight-bin gain > 0.05379 and edge charge < 0.05355 (rational)")


def basis(x):
    D = np.sqrt(x)
    total = np.cumsum(x)[:-1]
    indicator = np.arange(len(x))[:,None] <= np.arange(len(x)-1)
    return D[:,None]*(indicator-total)/np.sqrt(total*(1-total))


def check(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-12,atol=1e-12)


p,q = [np.array(x,dtype=float) for x in (p,q)]
e,f = basis(p),basis(q)
check(e.T@e,f.T@f)
g = 1/(2*math.cos(math.pi/7))
W = e@np.linalg.pinv(f)
R = g*(np.outer(np.sqrt(p),np.sqrt(q))+W/float(gamma))
check(np.triu(R,1),0)
check(R@np.sqrt(q),g*np.sqrt(p))
check(R.T@np.sqrt(p),g*np.sqrt(q))
assert np.linalg.norm(R,2) < 1
# Seven rows of 8*8. Matrix including handle has order 449.
N = 7*64
G = np.eye(N+1)
cross = np.einsum("il,j,k->ijkl",R,np.sqrt(q),np.sqrt(p)).reshape(64,64)
T = 7/(1+2*g)
for i in range(7):
    u,v = [slice(64*j,64*(j+1)) for j in (i,(i+1)%7)]
    G[u,v],G[v,u] = cross,cross.T
    G[-1,u] = G[u,-1] = np.sqrt(np.kron(p,q)/T)
assert np.linalg.eigvalsh(G).min() > -1e-12
for i,l in product(range(8),repeat=2):
    if i < l:
        check(cross[8*i:8*i+8,l::8],0)
print("PASS numerical simultaneous Gram on all seven edges and handle")


# CHORD. log_lo and log_hi allow arguments above and below one.
T_hi = 7*hi/(1+hi)
g3_lo = (2-2*hi)*2*lo
assert g2**2 > T_hi*Q("0.43")**2
assert g3_lo**2 > T_hi*Q("0.19")**2
# cos(pi/5)=(1+sqrt(5))/4, so 1-cos(pi/5)/lo > .1
assert (4*Q("0.9")*lo-1)**2 > 5
for l in range(1,7):
    assert Q(l,2)*log_hi(Q(7,l)) < Q(9,7)
assert log_lo(1+1/hi) > Q("0.74")
assert log_hi(Q(7)) < 2
assert log_hi(Q(11,10)) > Q("0.0099")
# log(6*10^7)<19 via (8/3)^19>6*10^7 and e>8/3
assert Q(8,3)**19 > 6*10**7
assert Q("0.0000001")*(1+19+1) < Q("0.000003")
lam = Q("0.0009")
assert Q(".2")*lam - 110*lam**2 >= Q(".00009")
for tau,r,net in [(Q(".002"),Q(".43"),Q(".000052")),
                  (Q(".0009"),Q(".19"),Q(".000007"))]:
    assert 2*tau*r*Q(".06")-12*tau*tau-Q(".000003") > net
print("PASS CHORD prediction, tail, coloring and both orbit constants (rational)")

# Enumerate one-step prefix cases. A shared past gives the same prediction
# regardless of how the empirical frequencies break the tie.
for a,b in product(range(7), (2,3)):
    chord = {a,(a+b)%7}
    for prediction in chord:
        scores = [int(x == prediction)-int(x in chord and x != prediction)
                  for x in range(7)]
        for x,y in product(range(7), repeat=2):
            if {x,y} == chord:
                assert scores[x]+scores[y] == 0
            elif x != y:
                assert (a if x in chord else x) != (a if y in chord else y)
print("PASS first difference cancellation and chord collapse")
