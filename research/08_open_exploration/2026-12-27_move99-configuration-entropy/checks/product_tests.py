"""Rational margins for product tests and finite posterior-pair replays."""
from fractions import Fraction as F
from itertools import combinations, product
from math import cos, pi, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def upper_root(x, n):
    lo, hi = 0, 10**10
    while hi-lo > 1:
        mid = (lo+hi)//2
        if F(mid, 10**9)**n >= x:
            hi = mid
        else:
            lo = mid
    y = F(hi, 10**9)
    assert (y-F(1, 10**9))**n < x <= y**n
    return y


def margins():
    a, b = F(".554958132"), F(".554958133")
    def polynomial(x):
        return x**3-2*x*x-x+1
    assert polynomial(a) > 0 > polynomial(b)
    v, w = 1-b, 1-a
    s, t = 7/(1+2*b)-1, 7/(1+2*a)-1
    assert F(".47") < 1/(1+2*b) < 1/(1+2*a) < F(".5")
    assert 1/(2*b) > F(".9")
    assert F(".44") < v and F(1, 4) < F(".44")*F(".57")
    assert 48*F(".57")**2 < 16
    assert F(4, 10**9) < F(1, 2*8000**2)
    assert 14*13+6+F(14*71+29, 450) < F(".47")*450
    assert 2*(F("7.5")*450+36) <= 8000
    # c=157/100 at t=1/5. For c=79/50 bound the optimized difference.
    assert (2+upper_root((v+b/5)**157, 100)-F(1, 10**9)
            > t+upper_root(F(1, 5)**157, 100))
    assert w**79 < (s-2)**50*(1-upper_root(b**79, 29))**29
    assert 2**4*b**7 < 1 and w**7 < (s-2)**4


def replay(code, reports):
    u = 1/(2*cos(pi/7))
    s = 7/(1+2*u)-1
    beta = u*u/(u*u+(1-u)**2/s)
    size = len(code[0])
    assert all(any(2 <= (i-j) % 7 <= 5 for i, j in zip(x, y))
               for x, y in combinations(code, 2))
    assert len({(x.count(0), x.count(1)+x.count(6)) for x in code}) == 1
    assert len({sum(y) for y in reports}) == 1
    def prob(x, y):
        def one(a):
            return 1 if a == 0 else u if a in (1, 6) else 0
        return prod(one(i) if j else 1-one(i) for i, j in zip(x, y))
    neighbors = {x: {y for y in reports if prob(x, y)} for x in code}
    r, = {len(n) for n in neighbors.values()}
    l, = {sum(y in n for n in neighbors.values()) for y in reports}
    assert r*l > 0
    tau = prob(code[0], next(iter(neighbors[code[0]])))
    inverse = len(reports)*s**(size-sum(reports[0]))/len(code)/(r*tau)**2
    moment = represented = total = 0.
    for x, z in product(code, repeat=2):
        mass = sum(prob(x, y)*prob(z, y)/s**(size-sum(y))
                   for y in product(range(2), repeat=size))/len(code)
        total += mass
        common = neighbors[x] & neighbors[z]
        if not common:
            continue
        represented += mass
        axes = [i for i in range(size) if x[i] in (1, 6) and z[i] in (1, 6)]
        j, = {sum(y[i] for i in axes) for y in common}
        q = len(common)*beta**j*(1-beta)**(len(axes)-j)
        moment += len(common)/(len(reports)*l*l*q)
    assert abs(moment-inverse*represented) < 1.e-10
    assert 0 < represented <= total <= 1+1.e-10


if __name__ == '__main__':
    margins()
    # Four rotations of 0126 have varied intersections and forced bits.
    x = (0, 1, 2, 6)
    for k in (1, 2):
        code = [x[i:]+x[:i] for i in range(4)]
        y = (1,)*k+(0,)*(4-k)
        replay(code, [y[i:]+y[:i] for i in range(4)])
    replay(list(product((1, 6), repeat=4)),
           [(1, 1, 0, 0), (0, 0, 1, 1)])
    print("PASS: product stability, scalar obstruction, posterior-pair identity")
