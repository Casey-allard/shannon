"""Exact scalar checks and numerical enumeration of the two-note torus."""
from fractions import Fraction as Q
from itertools import product
from math import cos, log, pi

lo, hi = Q(90096, 100000), Q(90098, 100000)


def cubic(x):
    return 8*x**3-4*x**2-4*x+1


assert cubic(lo) < 0 < cubic(hi)
assert (Q(15, 13)**14 * Q(803, 1000)**13 * Q(232, 100)) < 1
assert 2*hi-1 < Q(803, 1000) and 7*hi/(1+hi)-1 < Q(232, 100)
assert 4*hi**2*(2*hi-1)*(1-(2*lo-1)**2) < 1
for q in (lo, hi):
    u = 1/(2*q)
    s = 1+2*u
    assert 1-2/s > Q(5, 100)
    assert 0 < 1-(1+2*u**2)/2 < Q(1, 4)

q = cos(pi/7)
u = .5/q
s = 1+2*u
K = [1, u, 0, 0, 0, 0, u]
B = [sum(K[j]*K[i-j] for j in range(7))/s for i in range(7)]
C = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]
Z = list(product(range(7), repeat=2))


def kernel(A, x, y):
    return A[x[0]-y[0]]*A[x[1]-y[1]]


assert all(kernel(K,x,y) == (x == y) for x in C for y in C)
for weights in ([1]*10, list(range(1,11))):
    v = {x: a/sum(i*i for i in weights)**.5 for x,a in zip(C,weights)}
    G = {z: sum(v[x]*kernel(K,x,z) for x in C)/s**2 for z in Z}
    R = s**2*sum(a*a for a in G.values())
    assert abs(R-sum(v[x]*kernel(B,x,y)*v[y] for x in C for y in C)) < 1e-12
    joint = {(x,z): v[x]*kernel(K,x,z)*G[z]/R for x in C for z in Z}
    px = {x: sum(joint[x,z] for z in Z) for x in C}
    pz = {z: sum(joint[x,z] for x in C) for z in Z}
    e = sum(p*log(p*s*s/(px[x]*kernel(K,x,z))) for (x,z),p in joint.items() if p)
    left = sum(p*log((7/s)**2*p*p/v[x]**2) for x,p in px.items())+2*e
    right = sum(p*log(49*p) for p in pz.values() if p)-log(R)
    assert abs(left-right) < 1e-12 and right <= -15*log(R)
    loss = 0
    for axis in range(2):
        for j in range(7):
            line = [G[z] for z in Z if z[axis] == j]
            loss += sum((a-sum(line)/7)**2 for a in line)*s*s/R
    assert loss <= -log(R)/log(1/(2*q-1))
    for t in [-.5, .5]:
        D = [a*(1+t*B[0])-t*B[0]*b for a,b in zip(B,K)]
        assert sum(v[x]*kernel(D,x,y)*v[y] for x in C for y in C) <= 1
    print('R, entropy cost, total clue loss', R, right, loss)
