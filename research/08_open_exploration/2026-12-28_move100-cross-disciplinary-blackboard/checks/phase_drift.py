"""Outward integer transfer bounds for every fixed drift schedule."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def cubic(x):
    return 8*x**3-4*x**2-4*x+1


def bounds(a):
    # c=cos(pi/7), largest root of the cubic.
    l,h = F(9009688679,10**10),F(9009688680,10**10)
    assert cubic(l)<0<cubic(h)
    V = [(0,0),(l,h),(1-2*h*h,1-2*l*l),(4*l**3-3*l,4*h**3-3*h)]
    S = 100000
    low = [int(S*(1+a*x)) for x,y in V]
    high = [int(S*(1+a*y))+1 for x,y in V]
    low[0] = high[0] = int(S*(1-a))
    assert F(low[0],S)==1-a
    return [v+v[1:][::-1] for v in (low,high)]


def multiply(rows,cols):
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in rows]


def prove(a,k):
    letters = list(range(1 if a==1 else 0,7))
    pair = [(x,y) for x,y in product(letters,repeat=2) if (x-y)%7 in (0,1,6)]
    diag = [pair.index((x,x)) for x in letters]
    low,high = bounds(a)
    steps = []
    for d in range(7):
        def w(v,x,y):
            return v[y]*v[(y-x-d)%7]*v[(x+y-1)%7]
        upper = [[w(high,x,y) for x in letters] for y in letters]
        lower = [[w(low,x,i)*w(low,y,j) for x,y in pair] for i,j in pair]
        steps.append((upper,lower))
    unit = 10**8
    def visit(depth,U,L):
        if not depth:
            peak = 0
            for r,s in zip(U,L):
                bound = 0
                for v,z in zip(r,s):
                    if not z:
                        assert not v
                    else:
                        bound += (unit*v*v+z-1)//z
                peak = max(peak,bound)
            return peak
        return max(visit(depth-1,multiply(U,w),
                         multiply(L,[v[j] for j in diag] if depth==1 else v))
                   for w,v in steps)
    peak = visit(k,[[int(x==y) for y in letters] for x in letters],
                 [[int(x==i==j) for i,j in pair] for x in letters])
    assert peak*5**k < unit*16**k
    print(a,k,7**k,"schedules, upper bound",F(peak,unit),"< (16/5)^k")


if __name__ == "__main__":
    prove(F(1),4)
    prove(F(1,2),5)
