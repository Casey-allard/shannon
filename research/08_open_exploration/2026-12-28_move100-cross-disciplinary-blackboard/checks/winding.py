"""Exact Fourier margins and winding witnesses for the ten-square packing."""
from fractions import Fraction as F
from math import factorial
from itertools import product


def atan_sum(x):
    return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(16))


# Machin with alternating remainder
pi = 16*atan_sum(F(1, 5)) - 4*atan_sum(F(1, 239))
assert 20*F(1, 5)**33 < F(1, 10**20)
err = F(1, 10**12)
assert 11**60 * F(1, factorial(60)) + F(10, 10**20) < err


def trig(x, odd=0):
    assert abs(x) < 11
    return sum((-1)**i*x**(2*i+odd)/factorial(2*i+odd) for i in range(30))


a, b = F('.28728'), F('.76880')
for j in range(7):
    z = 2*j*pi/7
    y = z+2*pi/49
    bound = 1+F('1.0985')*trig(z)+F('.023455')*trig(z, 1)
    mult = 2*a*trig(3*y/2)+2*b*trig(y/2)
    assert bound-abs(mult) > F('.00009')+5*err

u = 1/(2*(trig(pi/7)-err))
# Weighted geometric mean at outer mass 1/4
assert 2*a > u and 2*b < 1+u
assert (2*a/u)*(2*b/(1+u))**3 > (1+F('.00025'))**4

C = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]
def diff(x, y):
    return tuple((v-u)%7 for u,v in zip(x,y))


def allowed(d):
    return all(2 <= t <= 5 for t in d)


assert all(x == y or any(2 <= t <= 5 for t in diff(x,y)) for x,y in product(C, repeat=2))
links = {x: [y for y in C if allowed(diff(x,y))] for x in C}
# Paths alternate between copies of C. Store only left-to-right increments.
def walks(x, depth):
    if not depth:
        yield [x]
    else:
        for y in links[x]:
            for path in walks(y, depth-1):
                yield [x]+path


def rank(depth):
    residues = set()
    for x in C:
        for p in walks(x, depth):
            if p[-1] != x:
                continue
            delta = [diff(p[j],p[j+1]) if j%2==0 else diff(p[j+1],p[j])
                     for j in range(depth)]
            net = [sum(r[::2])-sum(r[1::2]) for r in zip(*delta)]
            assert all(d%7==0 for d in net)
            residues.add(tuple((d//7)%7 for d in net))
    if any((a*d-b*c)%7 for (a,b),(c,d) in product(residues, repeat=2)):
        return 2
    return int(any(x or y for x,y in residues))


print("Fourier and gain tests passed. Ranks at lengths 4, 6 and 8:", [rank(j) for j in (4,6,8)])
