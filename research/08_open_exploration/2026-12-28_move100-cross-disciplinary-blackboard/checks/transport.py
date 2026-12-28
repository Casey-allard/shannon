"""Rational boundary proof and numerical Gram controls for TRANSPORT."""
from fractions import Fraction as Q
from itertools import product
import math
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")


def logs(x):
    """Enclose log x for x >= 1 by a positive series with geometric tail."""
    assert x >= 1
    z = (Q(x)-1)/(Q(x)+1)
    n = 64
    lo = 2*sum(z**j/j for j in range(1, 2*n, 2))
    return lo, lo + 2*z**(2*n+1)/((2*n+1)*(1-z*z))


def cubic(x):
    return 8*x**3-4*x*x-4*x+1


# The cosine is the largest root, with positive derivative on [.9,1].
a, b = Q("0.90096886"), Q("0.90096888")
assert cubic(a) < 0 < cubic(b)
t0, t1 = 7*a/(1+a), 7*b/(1+b)
c2, c3 = 2*a-1, (2-2*b)*2*a
lo7, hi7 = logs(7)
assert (t0-1)*logs(7/t1)[0]/hi7 > Q("0.88929")
cost = [None] + [(t1-1)*l*logs(Q(7,l))[1]/lo7 for l in range(1,7)]
for bits in product((0,1), repeat=7):
    l = sum(bits)
    if l in (0,7):
        continue
    w, z = [sum(abs(bits[i]-bits[(i+k)%7]) for i in range(7))
            for k in (2,3)]
    if l == 1:
        assert w == z == 2  # exact symbolic equality, 2(c2+c3) = T-1
    else:
        assert w*c2+z*c3 > cost[l]
print("PASS 126 boundaries and lower coefficient > 0.88929 (rational)")


def check(x, y):
    np.testing.assert_allclose(x, y, atol=2e-14, rtol=2e-14)


for n in (5, 7):
    q = math.cos(math.pi/n)
    T = n*q/(1+q)
    diff = (np.arange(n)[:,None]-np.arange(n)) % n
    K = np.eye(n)+((diff == 1) | (diff == n-1))/(2*q)
    P = (q+np.cos((n-1)*math.pi*diff/n))/(1+q)
    for gram, root in [(K,T), (P,n/T)]:
        assert np.linalg.eigvalsh(gram-np.ones_like(gram)/root).min() > -2e-14
    check(K*P, np.eye(n))
    check(K @ P, np.ones_like(K))
    check(P.sum()/n/T, 1)
    if n == 5:
        # Both steps on the diagonal. The second moves all weight off prefix.
        check(K.sum()/n/T, 1)
        check(K[0,1], P[0,2])
        continue
    check(P[0,2], 2*q-1)
    check(P[0,3], (1-P[0,2])*2*q)
    for slope in (2,4):
        assert all((slope*x)%n not in (0,1,n-1) for x in (1,n-1))
        check(K.sum()/n/T, n/T**2)
        missing = 3 if slope == 2 else 2
        for i in range(n):
            for sign in (-1,1):
                check(K[i, (slope*diff[i,:])%n == sign*missing%n].sum(), 0)
print("PASS numerical Gram checks, pentagon diagonal and both masked slopes")


def close(x, y):
    return (x-y)%7 in (0,1,6)


def old(i, mask):
    offsets = tuple(0 if i == j else 2 if i == (j+1)%7 else 1
                    for j in range(7) if mask & (1 << j))
    return offsets + tuple((i >> j) & 1 for j in range(3))


def separated(x, y):
    return any(not close(a, b) for a,b in zip(x,y,strict=True))


edges = {(i, (i+1)%7) for i in range(7)}
for mask in range(1, 127):
    red = {e for e in edges if mask & (1 << e[0])}
    assert 0 < len(red) < 7
    for i, j in product(range(7), repeat=2):
        if i == j:
            continue
        x, y = old(i, mask), old(j, mask)
        assert x != y
        assert separated(x,y) == ((i,j) in red or (j,i) in red)
        assert (not separated(x,y) and not close(i,j)) == (not close(i,j))
        assert separated(x+(i,2*i%7), y+(j,2*j%7))
        assert separated(x+old(i,127-mask), y+old(j,127-mask)) == close(i,j)
weights = [Q(x,12) for x in (3,1,2,2,1,3)]
s = [a+b for a,b in zip([0]+weights, weights+[0], strict=True)]
t = [1/(21*x) for x in s]
assert sum(weights) == 1 and t[0] == t[6] and sum(t[:-1]) == 1
assert all(Q(1,7)/x == 3*y for x,y in zip(s,t,strict=True))
print("PASS 126 cycle splits, correlated extensions and rational M=3 witness")
